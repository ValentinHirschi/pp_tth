//! Replay the complete published two-loop light-quark penta-bubble.
use pp_tth::master_bank::two_loop_transport::{
    CanonicalMasterRay, amflow_anchor, benchmark_points, from_bank_point, measured_values,
    selection, to_bank_point,
};
use serde_json::{Value, json};
use std::{path::Path, time::Instant};
use symbolica::prelude::*;
use symbolica_amflow::{FlowOptions, Precision, RunContext};

pub fn run(
    directory: &Path,
    family: &str,
    origin: usize,
    point: usize,
    height: Option<Rational>,
    reference_csv: Option<&Path>,
) -> Result<Value, String> {
    let p = Precision::decimal(105).map_err(|e| e.to_string())?;
    let destinations = benchmark_points(directory).map_err(|e| e.to_string())?;
    let end = destinations
        .get(point.checked_sub(1).ok_or("select s1 to s4")?)
        .ok_or("select s1 to s4")?;
    let (start, source_file) = if origin == 0 {
        (amflow_anchor(), "boundaries.m".to_owned())
    } else {
        let s = destinations
            .get(origin - 1)
            .ok_or("source must be s0..s4")?
            .clone();
        (s, format!("benchmarks/s{origin}.m"))
    };
    for x in [&start, end] {
        let event = to_bank_point(x).map_err(|e| e.to_string())?;
        if from_bank_point(&event, &x[5]).map_err(|e| e.to_string())? != *x {
            return Err(
                "two-loop physical chart failed the exact momentum-label round trip".into(),
            );
        }
        pp_tth::kinematics::PhaseSpacePoint::from_invariants(
            event.coordinates.map(|v| v.to_f64()),
            x[5].to_f64().sqrt(),
            x[6].to_f64().sqrt(),
            pp_tth::kinematics::Orientation::Negative,
        )
        .map_err(|e| e.to_string())?;
    }
    let (folder, _, _) = selection(family).map_err(|e| e.to_string())?;
    let source = measured_values(&directory.join(folder).join(&source_file), p)
        .map_err(|e| e.to_string())?;
    let reference = measured_values(
        &directory
            .join(folder)
            .join(format!("benchmarks/s{point}.m")),
        p,
    )
    .map_err(|e| e.to_string())?;
    let height = height.unwrap_or_else(|| Rational::from(0));
    let ray = CanonicalMasterRay::prepare_with_prescription(
        directory,
        family,
        &start,
        end,
        height.clone(),
    )
    .map_err(|e| e.to_string())?;
    eprintln!(
        "{family} s{origin}→s{point} prepared in {:.3}s",
        ray.preparation.as_secs_f64()
    );
    let options = FlowOptions {
        digits: 12,
        guard_digits: 10,
        workers: 1,
        ..Default::default()
    };
    let timer = Instant::now();
    let solution = ray
        .evaluate(Rational::from(1), &source, &options, &RunContext::default())
        .map_err(|e| e.to_string())?;
    let transport = timer.elapsed().as_secs_f64();
    let mut worst = [0f64; 5];
    let mut worst_ratio = 0f64;
    let mut top = Vec::new();
    for k in 0..5 {
        for (i, &r) in ray.master_rows.iter().enumerate() {
            let actual = &solution.coefficients[k][i];
            let want = &reference.coefficients[k][r - 1];
            let diff = p.norm(&p.sub(actual, want)).to_f64();
            let bound = solution.errors[k][i].to_f64() + reference.errors[k][r - 1].to_f64();
            let scaled = diff / p.norm(want).to_f64().max(1.);
            worst[k] = worst[k].max(scaled);
            worst_ratio = worst_ratio.max(if bound > 0. {
                diff / bound
            } else if diff == 0. {
                0.
            } else {
                f64::INFINITY
            });
            if ray.highest_sector_rows.contains(&r) {
                top.push(json!({"master":r,"weight":k,"re":actual.re.to_string(),"im":actual.im.to_string(),
                "absolute_error":solution.errors[k][i].to_string(),"reference_absolute_difference":diff}));
            }
            if diff > bound {
                return Err(format!(
                    "{family} s{point} master {}, weight {k} differs by {diff:e}, bound {bound:e}; actual {actual}, reference {want}",
                    r
                ));
            }
        }
    }
    let mut report = json!({"family":family,"source":format!("Febres Cordero et al., arXiv:2312.08131v2 ancillary {folder}/{source_file} at s{origin}"),
        "reference":format!("{folder}/benchmarks/s{point}.m; held-out published DiffExp solution"),
        "closed_system_rank":ray.master_rows.len(),"published_rows_in_closure":ray.master_rows,"highest_sector_master_rows":ray.highest_sector_rows,"nonzero_dlog_letters":ray.nonzero_letters,
        "registered_roots":ray.square_roots,"source_verified_digits":source.verified_digits,"reference_digits":reference.verified_digits,
        "positive_imaginary_qsq_height":height.to_string(),
        "real_on_shell_endpoints_checked":true,
        "source_coordinates":start.map(|r|r.to_string()),"destination_coordinates":end.clone().map(|r|r.to_string()),
        "preparation_seconds":ray.preparation.as_secs_f64(),"transport_seconds":transport,"transport_verified_digits":solution.verified_digits,
        "accepted_charts":solution.diagnostics.steps,"checked_complex_entries":5*ray.master_rows.len(),"weights":[0,1,2,3,4],
        "max_scaled_difference_by_weight":worst,"max_error_over_combined_allowance":worst_ratio,"highest_sector_values":top});
    if family == "T1-aux" {
        let count = report
            .as_object_mut()
            .unwrap()
            .remove("nonzero_dlog_letters")
            .unwrap();
        report["distinct_logarithmic_expressions"] = count;
        report["data_representation"] = json!(
            "published auxiliary differential equations with epsilon powers zero and one, transformed back to the canonical basis at the endpoint"
        );
    }
    if let Some(csv) = reference_csv {
        let data = std::fs::read_to_string(csv).map_err(|e| e.to_string())?;
        let tag = format!("s{point}");
        let mut seen = std::collections::BTreeSet::new();
        let mut maximum = 0f64;
        for line in data.lines().skip(1) {
            let r = line.split(',').collect::<Vec<_>>();
            if r.len() != 9 {
                return Err("invalid PentagonFunctions comparison row".into());
            }
            if r[0] != tag || r[1] != folder || r[7].is_empty() {
                continue;
            }
            let i = r[2].parse::<usize>().map_err(|e| e.to_string())?;
            let k = r[3].parse::<usize>().map_err(|e| e.to_string())?;
            let Ok(column) = ray.master_rows.binary_search(&i) else {
                continue;
            };
            if k > 4 || !seen.insert((i, k)) {
                return Err("invalid PentagonFunctions master or weight".into());
            }
            let re = r[7].parse::<f64>().map_err(|e| e.to_string())?;
            let im = r[8].parse::<f64>().map_err(|e| e.to_string())?;
            let z = &solution.coefficients[k][column];
            let diff = (z.re.to_f64() - re).hypot(z.im.to_f64() - im) / re.hypot(im).max(1.);
            maximum = maximum.max(diff);
        }
        if seen.is_empty() {
            return Err("no independent PentagonFunctions rows supplied for this endpoint".into());
        }
        report["independent_pentagon_functions"] = json!({"source":"arXiv:2611.12661v1, independently recombined numeric pentagon functions","complex_coefficients":seen.len(),"maximum_scaled_difference":maximum});
    }
    Ok(report)
}
