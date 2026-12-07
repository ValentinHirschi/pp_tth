use super::*;
use pp_tth::master_bank::{PhysicalConnection, PublishedBoundary};
use std::path::Path;
use symbolica::prelude::{Rational, RealLike};
use symbolica_amflow::{FlowOptions, Precision, RunContext};

pub fn run(input: &Value, channel: &str, directory: &Path, mode: &str) -> Result<Value, String> {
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
    let last = if mode == "values" || mode == "source" {
        3
    } else {
        2
    };
    let published = PublishedBoundary::load(directory, &keys, last).map_err(|e| e.to_string())?;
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
    if mode == "values" {
        report["master_rows"]=json!(keys.iter().zip(&published.ordered).map(|(key,s)|{
            json!({"key":key,"coefficients":s.coefficients.iter().map(|(&k,c)|
                json!({"power":k,"re":c.re.to_string(),"im":c.im.to_string(),"absolute_error":s.comparison_errors[&k].to_string()}))
                .collect::<Vec<_>>()})
        }).collect::<Vec<_>>());
        return Ok(report);
    }
    if mode == "source" {
        return Ok(report);
    }
    if mode != "warm" {
        return Err("expected source, keys, values or warm".into());
    }
    let dir = [1, 0, 0, 0, 0].map(Rational::from);
    let start = Instant::now();
    let connection =
        PhysicalConnection::new(&catalog, point, vec![dir]).map_err(|e| e.to_string())?;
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
    let mut timings = Vec::new();
    for step in [1, 2, 3] {
        let start = Instant::now();
        let result = bank
            .evaluate(&[Rational::from((step, 50))], &[], &options, &ctx)
            .map_err(|e| format!("ds={step}/50: {e}"))?;
        timings.push(json!({"s_displacement":format!("{step}/50"),"transport_seconds":start.elapsed().as_secs_f64(),"charts":result.diagnostics.steps,"verified_digits":result.verified_digits,"max_abs_finite_part":result.coefficients[2].iter().map(|v|p.norm(v).to_f64()).fold(0.,f64::max),"max_abs_finite_part_error":result.errors[2].iter().map(|v|v.to_f64()).fold(0.,f64::max)}));
    }
    report["transport"] = json!(timings);
    Ok(report)
}
