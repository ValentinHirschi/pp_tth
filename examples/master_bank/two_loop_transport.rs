//! Replay the complete published two-loop light-quark penta-bubble.
use pp_tth::master_bank::two_loop_transport::{
    CanonicalMasterRay, CanonicalValues, amflow_anchor, benchmark_points, from_bank_point,
    measured_values, selection, to_bank_point,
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
    let via = matches!(family, "T2-through-s1" | "T1-through-s1");
    let family = family.strip_suffix("-through-s1").unwrap_or(family);
    if via && (origin != 0 || point != 4) {
        return Err("the chained benchmark transports the AMFlow s0 source to s4 via s1".into());
    }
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
    let mut endpoints = vec![&start, end];
    if via {
        endpoints.push(&destinations[0]);
    }
    for x in endpoints {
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
    let (folder, rank, _) = selection(family).map_err(|e| e.to_string())?;
    let mut source = measured_values(&directory.join(folder).join(&source_file), p)
        .map_err(|e| e.to_string())?;
    let reference = measured_values(
        &directory
            .join(folder)
            .join(format!("benchmarks/s{point}.m")),
        p,
    )
    .map_err(|e| e.to_string())?;
    for (label, data) in [("source", &source), ("held-out reference", &reference)] {
        if data.coefficients.iter().any(|row| row.len() != rank) {
            return Err(format!(
                "the supplied {folder} {label} omits one or more of its {rank} published master rows"
            ));
        }
    }
    let options = FlowOptions {
        digits: 12,
        guard_digits: 10,
        workers: 1,
        ..Default::default()
    };
    let original_digits = source.verified_digits;
    let mut intermediate = None;
    let mut transported_germ = None;
    let mut transported_roots = Vec::new();
    let mut leg_start = &start;
    if via {
        let first = CanonicalMasterRay::prepare_with_prescription(
            directory,
            family,
            &start,
            &destinations[0],
            Rational::from((1, 8)),
        )
        .map_err(|e| e.to_string())?;
        let timer = Instant::now();
        let result = first
            .evaluate(Rational::from(1), &source, &options, &RunContext::default())
            .map_err(|e| e.to_string())?;
        let first_path = first
            .parameter_waypoints()
            .into_iter()
            .map(|x| x.to_canonical_string())
            .collect::<Vec<_>>();
        intermediate = Some(
            json!({"point":"s1","positive_imaginary_threshold_height":"1/8","affine_parameter_waypoints":first_path,"preparation_seconds":first.preparation.as_secs_f64(),"transport_seconds":timer.elapsed().as_secs_f64(),"charts":result.diagnostics.steps,"verified_digits":result.verified_digits,"source":"numerical transport of the original AMFlow s0 values"}),
        );
        transported_germ = result.germ;
        transported_roots = first.square_roots;
        source = CanonicalValues {
            coefficients: result.coefficients,
            errors: result.errors,
            verified_digits: result.verified_digits,
        };
        leg_start = &destinations[0];
    }
    let height = height.unwrap_or_else(|| Rational::from(0));
    let ray = CanonicalMasterRay::prepare_with_prescription(
        directory,
        family,
        leg_start,
        end,
        height.clone(),
    )
    .map_err(|e| e.to_string())?;
    if via {
        if transported_roots != ray.square_roots {
            return Err("the two physical legs have different labelled radical bases at s1".into());
        }
        let arrived = transported_germ
            .as_ref()
            .ok_or("transport did not return the radical sheets at s1")?;
        for (symbol, expected) in &ray.source_germ().sheets {
            let actual = arrived.sheets.get(symbol);
            if actual != Some(expected) {
                return Err(format!(
                    "radical {symbol} at s1 has sheet {actual:?}, expected {expected:?}"
                ));
            }
        }
    }
    eprintln!(
        "{family} s{origin}→s{point} prepared in {:.3}s",
        ray.preparation.as_secs_f64()
    );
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
        "registered_roots":ray.square_roots,"source_verified_digits":original_digits,"reference_digits":reference.verified_digits,
        "positive_imaginary_threshold_height":height.to_string(),
        "affine_parameter_waypoints":ray.parameter_waypoints().into_iter().map(|x|x.to_canonical_string()).collect::<Vec<_>>(),
        "real_on_shell_endpoints_checked":true,
        "source_coordinates":start.map(|r|r.to_string()),"destination_coordinates":end.clone().map(|r|r.to_string()),
        "preparation_seconds":ray.preparation.as_secs_f64(),"transport_seconds":transport,"transport_verified_digits":solution.verified_digits,
        "accepted_charts":solution.diagnostics.steps,"checked_complex_entries":5*ray.master_rows.len(),"weights":[0,1,2,3,4],
        "max_scaled_difference_by_weight":worst,"max_error_over_combined_allowance":worst_ratio,"highest_sector_values":top});
    if let Some(first) = intermediate {
        report["intermediate_transport"] = first;
        report["all_radical_sheets_match_at_intermediate_point"] = json!(true);
        report["reference_at_intermediate_point_loaded"] = json!(false);
    }
    if matches!(family, "T1" | "T1-255" | "T1-aux") {
        let count = report
            .as_object_mut()
            .unwrap()
            .remove("nonzero_dlog_letters")
            .unwrap();
        report["distinct_logarithmic_expressions"] = count;
        report["data_representation"] = json!(
            "published auxiliary differential equations with epsilon powers zero and one, transformed back to the canonical basis at the endpoint"
        );
        report["threshold_prescription"] = json!(
            "piecewise-linear complex affine parameter, with positive imaginary q²−4mt² reaching height/4 at its midpoint when height is positive"
        );
        if height == Rational::from(0) {
            report["positive_imaginary_qsq_height"] = json!("0");
        }
    } else {
        report["threshold_prescription"] = json!("q² receives +i*height*t*(1−t)");
        report["positive_imaginary_qsq_height"] = json!(height.to_string());
    }
    if folder == "T0"
        && let Some(file) = reference_csv
        && file.extension().is_some_and(|x| x == "json")
    {
        let reference: Value =
            serde_json::from_reader(std::fs::File::open(file).map_err(|e| e.to_string())?)
                .map_err(|e| e.to_string())?;
        let event = reference["results"]
            .as_array()
            .ok_or("missing independent quadrature results")?
            .iter()
            .find(|r| r["point"] == format!("s{point}"))
            .ok_or("missing independent physical event")?;
        let root = pp_tth::master_bank::two_loop_transport::pentagon_gram_root(directory, end, p)
            .map_err(|e| e.to_string())?;
        if p.norm(&root).is_zero() {
            return Err("singular five-point Gram determinant".into());
        }
        let finite = p.neg(&p.div(&solution.coefficients[3][17], &root));
        let re = finite.re.to_f64();
        let im = finite.im.to_f64();
        let entries = event["integrations"]
            .as_array()
            .ok_or("missing direct quadrature rows")?;
        let low = entries
            .iter()
            .find(|a| a["order"] == 64)
            .ok_or("missing preceding quadrature order")?;
        let value = |v: &Value| -> Result<(f64, f64), String> {
            Ok((
                v["finite_moment"]["re"]
                    .as_f64()
                    .ok_or("missing real part")?,
                v["finite_moment"]["im"]
                    .as_f64()
                    .ok_or("missing imaginary part")?,
            ))
        };
        let (lre, lim) = value(low)?;
        let mut checks = Vec::new();
        for row in entries.iter().filter(|a| a["order"] == 128) {
            let (a, b) = value(row)?;
            let diff = (re - a).hypot(im - b);
            let allowance = 4. * (a - lre).hypot(b - lim)
                + solution.errors[3][17].to_f64() / p.norm(&root).to_f64()
                + 16. * f64::EPSILON * re.hypot(im);
            if diff > allowance {
                return Err(format!(
                    "two-loop signed finite moment disagrees with direct quadrature: {diff:e} > {allowance:e}"
                ));
            }
            checks.push(json!({"integration_order":row["integration_order"],"order":128,"relative_residual":diff/re.hypot(im),"absolute_allowance":allowance}));
        }
        if checks.len() != 2 {
            return Err("two independent order-128 parameter integrations are required".into());
        }
        report["unpinched_two_loop_hv_finite_moment"] = json!({"graphs":["D108","D109"],"formula":"−T0 I18[3]/√Δ5","root_re":root.re.to_string(),"root_im":root.im.to_string(),"value_re":finite.re.to_string(),"value_im":finite.im.to_string(),"direct_quadratures":checks});
        return Ok(report);
    }
    if let Some(csv) = reference_csv {
        let data = std::fs::read_to_string(csv).map_err(|e| e.to_string())?;
        let tag = format!("s{point}");
        let mut seen = std::collections::BTreeSet::new();
        let mut maximum = 0f64;
        let mut max_ratio = 0f64;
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
            let archived = &reference.coefficients[k][i - 1];
            let scale = re.hypot(im).max(1.);
            let independent_spread = (archived.re.to_f64() - re).hypot(archived.im.to_f64() - im);
            let allowance = (independent_spread
                + solution.errors[k][column].to_f64()
                + reference.errors[k][i - 1].to_f64())
                / scale
                + 16. * f64::EPSILON;
            if diff > allowance {
                return Err(format!(
                    "independent pentagon function mismatch at {folder} row {i} weight {k}"
                ));
            }
            max_ratio = max_ratio.max(diff / allowance);
        }
        if folder == "T2" && seen.len() != 5 * ray.master_rows.len() {
            return Err("incomplete independent T2 pentagon-function table".into());
        }
        if seen.is_empty() {
            return Err("no independent PentagonFunctions rows supplied for this endpoint".into());
        }
        report["independent_pentagon_functions"] = json!({"source":"arXiv:2611.12661v1, independently recombined numeric pentagon functions","complex_coefficients":seen.len(),"maximum_scaled_difference":maximum,"maximum_difference_over_2024_to_2026_spread_plus_transport_error":max_ratio});
    }
    Ok(report)
}
