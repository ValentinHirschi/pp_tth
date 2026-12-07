//! Evaluate native master weights using the independent ordered OneLOop scalar table.
//! full_oneloop [both|qqbar|gg] [all|archived|nearby2|sqrt490|sqrt750|sqrt1200|authors]
//!              [--requirements] [--last -2|-1|0] [--oracle-dir DIRECTORY] [--table POINT_TABLE_JSON]
#[allow(
    dead_code,
    reason = "the native and independent validation examples use different shared entry points"
)]
#[path = "support/full_comparison.rs"]
mod full_comparison;
#[allow(
    dead_code,
    reason = "the native benchmark also uses the elementary supplement"
)]
#[path = "support/ordered_scalar_bank.rs"]
mod ordered_scalar_bank;
#[path = "full_oneloop/sensitivity.rs"]
mod sensitivity;
use full_comparison::{
    Publication, compare_detail_at_scale, physical_events_with_charts, published_event,
};
use ordered_scalar_bank::OrderedBank;
use pp_tth::{
    families::Channel, kinematics::PhaseSpacePoint, master_bank::BankPoint,
    virtual_amplitude::VirtualProcess,
};
use serde_json::json;
use std::{collections::BTreeMap, fs, path::PathBuf, time::Instant};

struct Event {
    name: String,
    at: BankPoint,
    point: PhaseSpacePoint,
    scale: f64,
}
fn events(selection: &str, publication: &Publication) -> Result<Vec<Event>, String> {
    let mut out = Vec::new();
    for (name, point, at) in physical_events_with_charts()? {
        if selection == "all" || name == selection {
            out.push(Event {
                name,
                point,
                at,
                scale: 1.,
            });
        }
    }
    if selection == "authors" || selection == "all" {
        let (at, point) = published_event()?;
        out.push(Event {
            name: "authors".into(),
            point,
            at,
            scale: publication.mu.powi(2),
        });
    }
    if out.is_empty() {
        return Err(format!("unknown OneLOop event {selection}"));
    }
    Ok(out)
}

fn main() -> Result<(), String> {
    let mut args = std::env::args().skip(1);
    let channel = args.next().unwrap_or_else(|| "both".into());
    let selection = args.next().unwrap_or_else(|| "all".into());
    let mut requirements = false;
    let mut table_file: Option<PathBuf> = None;
    let mut last = 0;
    let mut dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("benchmarks/oracle");
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--requirements" => requirements = true,
            "--table" => table_file = Some(args.next().ok_or("missing point table")?.into()),
            "--last" => {
                last = args
                    .next()
                    .ok_or("missing epsilon order")?
                    .parse::<i32>()
                    .map_err(|e| e.to_string())?
            }
            "--oracle-dir" => dir = args.next().ok_or("missing oracle directory")?.into(),
            _ => return Err(format!("unknown option {arg}")),
        }
    }
    if !(-2..=0).contains(&last) {
        return Err("OneLOop comparison supports orders -2 through 0".into());
    }
    let channels: Vec<_> = match channel.as_str() {
        "both" => vec![("qqbar", Channel::Qqbar), ("gg", Channel::Gg)],
        "qqbar" => vec![("qqbar", Channel::Qqbar)],
        "gg" => vec![("gg", Channel::Gg)],
        _ => return Err(format!("unknown channel {channel}")),
    };
    if table_file.is_some() && (channels.len() != 1 || selection == "all") {
        return Err("--table requires one physical event and one channel".into());
    }
    let table = table_file
        .as_deref()
        .map(pp_tth::contraction::PointReductionTable::open)
        .transpose()?;
    let bank = OrderedBank::load(&dir)?;
    let published = Publication::load()?;
    let points = events(&selection, &published)?;
    let read = |name: &str| fs::read_to_string(dir.join(name)).map_err(|e| e.to_string());
    let madloop = read("full_laurent.csv")?;
    let authors = read("authors_madloop.csv")?;
    let mut problems = Vec::new();
    for (name, ch) in channels {
        let time = Instant::now();
        let process = VirtualProcess::new(ch)?;
        let prepare = time.elapsed().as_secs_f64();
        for event in &points {
            let weights = match &table {
                Some(t) => process.project_at_with_table(&event.point, last, t)?,
                None => process.project_at(&event.point, last)?,
            };
            let demand = weights.required_master_orders();
            let needed:Vec<_>=demand.iter().enumerate().filter_map(|(col,k)|k.filter(|n|*n>0).map(|n|json!({"column":col,"lines":weights.master_order()[col].masses.len(),"through":n}))).collect();
            let mut row = json!({"channel":name,"point":event.name,"requested_through":last,"required_positive":needed,"preparation_seconds":prepare,"numerator_seconds":weights.numerator_seconds,"reduction_seconds":weights.reduction_seconds});
            let measured = bank.series(&event.name, name, weights.master_order())?;
            let mut missing = BTreeMap::new();
            for (i, n) in demand.iter().enumerate() {
                if let Some(k) = n {
                    for eps in -2..=*k {
                        if !measured[i].coefficients.contains_key(&eps) {
                            missing.entry(i).or_insert_with(Vec::new).push(eps);
                        }
                    }
                }
            }
            row["missing_scalar_orders"] = json!(missing);
            if requirements {
                row["status"] = json!("requirements");
                println!("{row}");
                continue;
            }
            if !missing.is_empty() {
                row["status"] = json!("missing_scalar_orders");
                problems.push(format!(
                    "{name}/{} missing scalar orders {missing:?}",
                    event.name
                ));
                println!("{row}");
                continue;
            }
            let result = weights.assemble_supplied(
                &event.at,
                weights.master_order(),
                &measured,
                "OneLOop ordered unit corners, independently checked scalar epsilon coefficients",
                event.scale,
            )?;
            if last == 0 {
                row["positive_order_finite_contributions"] = json!(
                    sensitivity::finite_contributions(&weights, &event.at, &measured, event.scale)?
                );
            }
            let (reference, scale) = if event.name == "authors" {
                (&authors, Some("mu_mt"))
            } else {
                (&madloop, None)
            };
            // Print complete residuals even when the independently generated reference is unavailable or disagrees.
            match compare_detail_at_scale(&result, name, &event.name, reference, scale) {
                Ok(comparison) => {
                    let ratio = comparison.summary.maximum_over_born;
                    if ratio > 1e-7 {
                        problems.push(format!(
                            "{name}/{} MadLoop Born-scaled discrepancy {ratio:.5e}",
                            event.name
                        ));
                    }
                    row["status"] = json!(if ratio > 1e-7 { "mismatch" } else { "compared" });
                    row["madloop"] = json!(comparison);
                }
                Err(e) => {
                    row["status"] = json!("reference_error");
                    row["reference_error"] = json!(e);
                    problems.push(format!("{name}/{} {e}", event.name));
                }
            }
            if name == "gg" && event.name == "authors" {
                let (paper, difference, precision) = published.compare(&result)?;
                let n = result.epsilon_powers.len();
                row["authors_renormalized_real"] = json!({"computed":&paper[..n],"expected":&published.real[..n],"difference":difference,"within_printed_precision":precision});
            }
            row["diagnostics"] = json!(result.diagnostics);
            row["spin_sum_propagated_scalar_error"] = json!(result.master_abs_error);
            row["spin_sum_projection_roundoff_estimate"] =
                json!(result.projection_roundoff_estimate);
            row["bare_sum"] = json!(result.bare_interference);
            row["renormalized_sum"] = json!(result.renormalized_interference);
            row["born_sum"] = json!(result.born);
            println!("{row}");
        }
    }
    if !problems.is_empty() {
        return Err(problems.join("; "));
    }
    Ok(())
}
