use pp_tth::{families::ScalarSector, transport::MasterSolution};
use serde_json::{Value, json};
use std::collections::BTreeMap;
use symbolica::prelude::RealLike;
use symbolica_amflow::{LaurentExpansion, Precision};

pub fn compare_masters(
    keys: &[ScalarSector],
    measured: &[LaurentExpansion],
    sol: &MasterSolution,
) -> Result<(Value, bool), String> {
    let p = Precision::decimal(75).map_err(|e| e.to_string())?;
    if measured.len() != keys.len() || sol.coefficients.len() != sol.errors.len() {
        return Err("incompatible transported and reference master dimensions".into());
    }
    let mut by_order: BTreeMap<i32, (usize, f64, f64)> = BTreeMap::new();
    let mut rows = Vec::new();
    let mut within = true;
    for (column, (key, raw)) in keys.iter().zip(measured).enumerate() {
        let mut cells = Vec::new();
        for (&eps, want) in &raw.coefficients {
            let Ok(index) = usize::try_from(eps + 2) else {
                continue;
            };
            let Some(order) = sol.coefficients.get(index) else {
                continue;
            };
            let got = order.get(column).ok_or("missing transported master")?;
            let error = p.norm(&p.sub(got, want)).to_f64();
            let magnitude = p.norm(want).to_f64().max(1.0);
            let native = sol.errors[index][column].to_f64();
            let reference = raw
                .comparison_errors
                .get(&eps)
                .ok_or("missing independent master error")?
                .to_f64();
            let allowance = native + reference;
            if !error.is_finite() || !allowance.is_finite() || allowance <= 0.0 {
                return Err("invalid master residual or uncertainty".into());
            }
            let ratio = error / allowance;
            within &= error <= allowance;
            let item = by_order.entry(eps).or_default();
            item.0 += 1;
            item.1 = item.1.max(error / magnitude);
            item.2 = item.2.max(ratio);
            cells.push(json!({"epsilon":eps,"computed":[got.re.to_f64(),got.im.to_f64()],"reference":[want.re.to_f64(),want.im.to_f64()],"absolute_error":error,"scaled_error":error/magnitude,"transport_allowance":native,"reference_allowance":reference,"difference_over_allowance":ratio}));
        }
        rows.push(json!({"column":column,"lines":key.masses.len(),"coefficients":cells}));
    }
    let orders=by_order.into_iter().map(|(eps,(count,scaled,ratio))|json!({"epsilon":eps,"count":count,"max_scaled_absolute":scaled,"max_difference_over_allowance":ratio})).collect::<Vec<_>>();
    Ok((
        json!({"per_order":orders,"within_combined_allowances":within,"masters":rows}),
        within,
    ))
}

/// Quark columns are selected from the one transported gluon basis by scalar
/// key. Check the independently labelled quark controls through every available
/// order against the corresponding column actually validated above.
pub fn verify_subset(
    shared: &[ScalarSector],
    controls: &[LaurentExpansion],
    subset: &[ScalarSector],
    measured: &[LaurentExpansion],
) -> Result<Value, String> {
    let by_key: BTreeMap<_, _> = shared.iter().enumerate().map(|(i, key)| (key, i)).collect();
    if subset.len() != measured.len()
        || controls.len() != shared.len()
        || by_key.len() != shared.len()
    {
        return Err("invalid scalar subset or repeated shared key".into());
    }
    let p = Precision::decimal(75).map_err(|e| e.to_string())?;
    let mut count = 0;
    let mut identical = 0;
    let mut max_ratio = 0_f64;
    let mut columns = Vec::new();
    for (key, row) in subset.iter().zip(measured) {
        let &column = by_key
            .get(key)
            .ok_or("independent quark scalar sector absent from shared bank")?;
        for (&power, coefficient) in &row.coefficients {
            let Some(shared_value) = controls[column].coefficients.get(&power) else {
                continue;
            };
            let shared_error = controls[column]
                .comparison_errors
                .get(&power)
                .ok_or("missing independent shared-master uncertainty")?;
            let quark_error = row
                .comparison_errors
                .get(&power)
                .ok_or("missing independent quark uncertainty")?;
            let residual = p.norm(&p.sub(shared_value, coefficient)).to_f64();
            let allowance = shared_error.to_f64() + quark_error.to_f64();
            if !residual.is_finite() || !allowance.is_finite() || residual > allowance {
                return Err(format!(
                    "quark controls disagree at shared column {column}, epsilon^{power}: {residual:e}, allowance {allowance:e}"
                ));
            }
            if allowance > 0.0 {
                max_ratio = max_ratio.max(residual / allowance);
            }
            if shared_value == coefficient && shared_error == quark_error {
                identical += 1;
            }
            count += 1;
        }
        columns.push(column);
    }
    Ok(
        json!({"quark_columns_in_shared_order":columns,"compared_coefficient_and_error_pairs":count,"identical_coefficient_and_error_pairs":identical,"maximum_difference_over_combined_allowance":max_ratio}),
    )
}
