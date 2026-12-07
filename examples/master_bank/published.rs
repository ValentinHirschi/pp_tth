use super::*;
use pp_tth::master_bank::{LowerControls, PhysicalConnection, PublishedBoundary};
use pp_tth::{
    kinematics::{Orientation, PhaseSpacePoint},
    transport::MasterSolution,
};
use std::path::Path;
use symbolica::prelude::{Complex, Float, Rational, RealLike};
use symbolica_amflow::{FlowOptions, Precision, RunContext};

pub fn run(
    input: &Value,
    channel: &str,
    directory: &Path,
    mode: &str,
    oracle: Option<&Path>,
) -> Result<Value, String> {
    let inventory: Inventory =
        serde_json::from_value(input["channels"][channel]["inventory"].clone())
            .map_err(|e| e.to_string())?;
    let catalog = SectorCatalog::new(&inventory);
    let point = PublishedBoundary::point();
    let inv = std::array::from_fn(|i| match i {
        0 => Rational::from(1),
        1 => point.higgs_mass_squared.clone(),
        _ => point.coordinates[i - 2].clone(),
    });
    let keys = CommonBank::new(&catalog, Q, inv, Rational::from((17, 5)))?
        .masters()
        .cloned()
        .collect::<Vec<_>>();
    if mode == "keys" {
        return Ok(json!({"masters":keys}));
    }
    let oracle = oracle
        .map(|path| -> Result<_, String> {
            let name = path
                .file_stem()
                .and_then(|s| s.to_str())
                .ok_or("invalid scalar reference filename")?;
            let errors = if name == "ordered_scalar_bank" {
                path.with_file_name("ordered_scalar_errors.csv")
            } else {
                path.with_file_name(format!("{name}_errors.csv"))
            };
            Ok((
                std::fs::read_to_string(path).map_err(|e| e.to_string())?,
                std::fs::read_to_string(errors).map_err(|e| e.to_string())?,
            ))
        })
        .transpose()?;
    let last = if matches!(mode, "values" | "source" | "condition" | "condition-values") {
        3
    } else {
        2
    };
    let mut published =
        PublishedBoundary::load(directory, &keys, last).map_err(|e| e.to_string())?;
    if matches!(mode, "condition" | "condition-values") {
        let (input, errors) = oracle
            .as_ref()
            .ok_or("condition requires independent scalar values and errors")?;
        let controls = read_controls(input, errors, channel, &keys)?;
        published
            .refine_with_lower_orders(&point, &keys, &controls)
            .map_err(|e| e.to_string())?;
    }
    let mut report = published.report.clone();
    let tad = keys
        .iter()
        .position(|k| k.masses == [Mass::Top])
        .ok_or("missing tadpole")?;
    let p = Precision::decimal(80).map_err(|e| e.to_string())?;
    let tad_coeffs = [0., 1., 1. - 0.5772156649015329];
    for (order, want) in (-2..=0).zip(tad_coeffs) {
        let val = &published.ordered[tad];
        let diff = (val.coefficients[&order].re.to_f64() - want)
            .hypot(val.coefficients[&order].im.to_f64());
        if diff > val.comparison_errors[&order].to_f64() + 5e-16 {
            return Err(format!(
                "published tadpole at ε^{order}: {} vs {want}, allowance {}",
                val.coefficients[&order], val.comparison_errors[&order]
            ));
        }
    }
    report["tadpole_checked_orders"] = json!([-2, -1, 0]);
    if matches!(mode, "values" | "condition-values") {
        report["master_rows"]=json!(keys.iter().zip(&published.ordered).map(|(key,s)|{
            json!({"key":key,"coefficients":s.coefficients.iter().map(|(&k,c)|
                json!({"power":k,"re":c.re.to_string(),"im":c.im.to_string(),"absolute_error":s.comparison_errors[&k].to_string()}))
                .collect::<Vec<_>>()})
        }).collect::<Vec<_>>());
        return Ok(report);
    }
    if matches!(mode, "source" | "condition") {
        return Ok(report);
    }
    if !matches!(mode, "warm" | "full-warm") {
        return Err(
            "expected source, keys, values, condition, condition-values, warm or full-warm".into(),
        );
    }
    let mt = published.top_mass_squared.to_f64().sqrt();
    let mh = mt * point.higgs_mass_squared.to_f64().sqrt();
    let start = Instant::now();
    let full = mode == "full-warm";
    let cache = std::env::var_os("PP_TTH_BENCH_CACHE").map(std::path::PathBuf::from);
    let connection = if full {
        match &cache {
            Some(path) => PhysicalConnection::standard_cached(path, &catalog, point),
            None => PhysicalConnection::standard(&catalog, point),
        }
    } else {
        let direction = vec![[1, 0, 0, 0, 0].map(Rational::from)];
        match &cache {
            Some(path) => PhysicalConnection::new_cached(path, &catalog, point, direction),
            None => PhysicalConnection::new(&catalog, point, direction),
        }
    }
    .map_err(|e| e.to_string())?;
    report["connection"] = json!({
        "independent_variables":connection.directions.len(),
        "seconds":connection.construction.as_secs_f64(),
        "scalar_geometry_seconds":connection.scalar_geometry.as_secs_f64(),
        "scalar_derivatives_seconds":connection.scalar_derivatives.as_secs_f64(),
        "restored_raw_derivative_rows":connection.restored_derivative_rows,
        "restored_projected_system":connection.restored_projected_system,
        "cumulative_raw_derivative_seconds":connection.cumulative_raw_derivatives.as_secs_f64()
    });
    eprintln!(
        "{channel} connection completed in {:.3}s",
        connection.construction.as_secs_f64()
    );
    let options = FlowOptions {
        digits: 4,
        guard_digits: 8,
        workers: 1,
        ..Default::default()
    };
    let ctx = RunContext::default();
    let bank = connection
        .prepare_supplied(
            &published.point,
            &published.masters,
            published.ordered,
            2,
            &options,
            &ctx,
        )
        .map_err(|e| e.to_string())?;
    report["connection_and_kernel_seconds"] = json!(start.elapsed().as_secs_f64());
    report["kernel"] = json!({
        "seconds":bank.preparation().physical_connection.as_secs_f64(),
        "cache_hit":bank.preparation().kernel_cache_hit,
        "cache_key":bank.preparation().kernel_cache_key
    });
    report["anchor_provenance"] = json!(bank.source_provenance());
    let mut timings = Vec::new();
    for step in [1, 2, 3] {
        let delta = Rational::from((step, 1000));
        let displacements = if full {
            [1, 3, -4, 5, -6]
                .map(|n| &delta / &Rational::from(n))
                .to_vec()
        } else {
            vec![delta.clone()]
        };
        let destination = bank
            .connection
            .anchor
            .displaced(&bank.connection.directions, &displacements)
            .map_err(|e| e.to_string())?;
        let event = PhaseSpacePoint::from_invariants(
            destination.coordinates.clone().map(|v| v.to_f64()),
            mt,
            mh,
            if full {
                Orientation::Negative
            } else {
                Orientation::Positive
            },
        )
        .map_err(|e| e.to_string())?;
        let start = Instant::now();
        let result = bank
            .evaluate_at(&destination, &options, &ctx)
            .map_err(|e| format!("ds={delta}: {e}"))?;
        let elapsed = start.elapsed().as_secs_f64();
        let event_id = if full {
            format!("authors_mix{step}")
        } else {
            format!("authors_s{step}")
        };
        let mut item = json!({"event":event_id,"s_displacement":delta.to_string(),
            "affine_displacements":displacements.iter().map(ToString::to_string).collect::<Vec<_>>(),
            "real_momenta_validated":true,"four_volume_over_mt4":event.invariants().signed_volume,
            "transport_seconds":elapsed,"charts":result.diagnostics.steps,"verified_digits":result.verified_digits,
            "max_abs_finite_part":result.coefficients[2].iter().map(|v|p.norm(v).to_f64()).fold(0.,f64::max),
            "max_abs_finite_part_error":result.errors[2].iter().map(|v|v.to_f64()).fold(0.,f64::max)});
        if let Some((rows, errors)) = &oracle {
            item["independent_scalar_check"] = compare(
                rows,
                errors,
                &event_id,
                channel,
                &bank.connection.masters,
                &result,
                p,
            )?;
        }
        timings.push(item);
    }
    report["transport"] = json!(timings);
    Ok(report)
}

fn compare(
    table: &str,
    errors: &str,
    event: &str,
    channel: &str,
    keys: &[pp_tth::families::ScalarSector],
    solution: &MasterSolution,
    p: Precision,
) -> Result<Value, String> {
    let mut seen = vec![false; keys.len()];
    let mut max_error = [0f64; 3];
    let mut max_ratio = 0f64;
    let mut bounds = errors.lines().skip(1);
    for line in table.lines().skip(1) {
        let cells: Vec<_> = line.split(',').collect();
        let uncertainties = bounds
            .next()
            .ok_or("incomplete scalar error file")?
            .split(',')
            .collect::<Vec<_>>();
        if cells.len() != 11 || uncertainties.len() != 8 || cells[..5] != uncertainties[..5] {
            return Err("malformed independent scalar CSV row".into());
        }
        if cells[0] != event || cells[1] != channel {
            continue;
        }
        let col = cells[2].parse::<usize>().map_err(|e| e.to_string())?;
        if col >= keys.len()
            || seen[col]
            || cells[3].parse::<usize>().map_err(|e| e.to_string())? != keys[col].masses.len()
        {
            return Err("inconsistent independent scalar order or repeated column".into());
        }
        seen[col] = true;
        for k in 0..3 {
            let parse = |s: &str| {
                rug::Float::parse(s)
                    .map(|v| Float::with_val(p.bits, rug::Float::with_val(p.bits, v)))
                    .map_err(|e| e.to_string())
            };
            let want = Complex::new(parse(cells[5 + k * 2])?, parse(cells[6 + k * 2])?);
            let diff = p
                .norm(&p.sub(&solution.coefficients[k][col], &want))
                .to_f64();
            let scale = p.norm(&want).to_f64().max(1.);
            max_error[k] = max_error[k].max(diff / scale);
            let oracle_error = uncertainties[5 + k]
                .parse::<f64>()
                .map_err(|e| e.to_string())?;
            let bound = solution.errors[k][col].to_f64() + oracle_error;
            max_ratio = max_ratio.max(diff / bound);
            if diff > bound {
                return Err(format!(
                    "{event} {channel} column {col}, ε^{} differs from OneLOop by {diff:e}, allowance {bound:e}",
                    k as i32 - 2
                ));
            }
        }
    }
    if bounds.next().is_some() || seen.iter().any(|&checked| !checked) {
        return Err(format!(
            "incomplete independent oracle at {event} in {channel}"
        ));
    }
    Ok(
        json!({"complex_coefficients":3*keys.len(),"orders":[-2,-1,0],"maximum_scaled_absolute_difference_by_order":max_error,
        "maximum_difference_over_combined_allowance":max_ratio,"reference":"quadruple-precision OneLOop, normalized to d^Dk/(i pi^(D/2)) and compared with the transported complex coefficient"}),
    )
}

fn read_controls(
    table: &str,
    errors: &str,
    channel: &str,
    keys: &[pp_tth::families::ScalarSector],
) -> Result<Vec<LowerControls>, String> {
    let p = Precision::decimal(95).map_err(|e| e.to_string())?;
    let parse = |s: &str| {
        rug::Float::parse(s)
            .map(|v| Float::with_val(p.bits, rug::Float::with_val(p.bits, v)))
            .map_err(|e| e.to_string())
    };
    let mut rows = vec![LowerControls::new(); keys.len()];
    let mut bounds = errors.lines().skip(1);
    for line in table.lines().skip(1) {
        let cols = line.split(',').collect::<Vec<_>>();
        let uncertainty = bounds
            .next()
            .ok_or("missing lower reference error row")?
            .split(',')
            .collect::<Vec<_>>();
        if cols.len() != 11 || uncertainty.len() != 8 || cols[..5] != uncertainty[..5] {
            return Err("lower reference labels or dimensions disagree".into());
        }
        if cols[0] != "authors" || cols[1] != channel {
            continue;
        }
        let index = cols[2].parse::<usize>().map_err(|e| e.to_string())?;
        if index >= keys.len()
            || !rows[index].is_empty()
            || cols[3].parse::<usize>().map_err(|e| e.to_string())? != keys[index].masses.len()
        {
            return Err("invalid lower reference column".into());
        }
        for k in 0..3 {
            rows[index].insert(
                k as i32 - 2,
                (
                    Complex::new(parse(cols[5 + 2 * k])?, parse(cols[6 + 2 * k])?),
                    parse(uncertainty[5 + k])?,
                ),
            );
        }
    }
    if bounds.next().is_some() || rows.iter().any(|r| r.len() != 3) {
        return Err("incomplete independent lower-order data".into());
    }
    Ok(rows)
}
