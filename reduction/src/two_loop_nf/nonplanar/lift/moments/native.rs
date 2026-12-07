//! A full native off-shell numerator uses binary64 high and low parts. Independent maximal
//! and single-pinched expansions bind the chart and rule out double counting.
use super::{Complex, Powers, Q, Source, input_weights};
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Deserialize)]
struct FullRow {
    powers: Powers,
    epsilon_coefficients: Vec<[f64; 2]>,
    epsilon_coefficients_low: Vec<[f64; 2]>,
}
fn component(w: &[Complex], i: usize, j: usize) -> Q {
    w.get(i).map(|c| c[j].clone()).unwrap_or_default()
}
pub(super) fn merge(doc: &Value, full: &Value, source: &mut Vec<Source>) -> Result<Value, String> {
    for key in [
        "native_id",
        "native_dot_sha256",
        "source_numerator_sha256",
        "helicity_index",
        "ordered_colour_index",
        "physical_edge_order",
        "point",
    ] {
        if doc.get(key).is_none() || doc[key] != full[key] {
            return Err(format!("full graph numerator differs at {key}"));
        }
    }
    for key in [
        "edge_order",
        "isp_forms",
        "isp_constants",
        "chart_coordinates",
        "native_id",
        "helicity",
        "colour",
    ] {
        if doc["input_chart"][key] != full["input_chart"][key] {
            return Err(format!("full off-shell chart differs at {key}"));
        }
    }
    if full["input_chart"]["retain_all_propagators"] != true {
        return Err("full scalar source must retain all propagators".into());
    }
    let known: BTreeMap<_, _> = source
        .iter()
        .enumerate()
        .map(|(i, s)| (s.powers, i))
        .collect();
    let declared: BTreeMap<usize, usize> =
        serde_json::from_value(full["rows_by_surviving_physical_lines"].clone())
            .map_err(|e| e.to_string())?;
    let rows: Vec<FullRow> =
        serde_json::from_value(full["rows"].clone()).map_err(|e| e.to_string())?;
    let inputs = rows.len();
    let mut counts = BTreeMap::<usize, usize>::new();
    let mut seen = BTreeSet::new();
    let mut present_overlap = 0;
    let mut largest_disagreement = 0f64;
    let mut high_plus_low_diff = 0f64;
    for row in rows {
        let n = row.powers;
        let lines = n[..8].iter().filter(|&&i| i > 0).count();
        if n[..8].iter().any(|&a| a > 1) || n[8..].iter().any(|&a| a > 0) || !seen.insert(n) {
            return Err("repeated native numerator label or non-polynomial source".into());
        }
        if row.epsilon_coefficients.len() != row.epsilon_coefficients_low.len() {
            return Err("high/low regulator orders differ".into());
        }
        let high = input_weights(row.epsilon_coefficients)?;
        let low = input_weights(row.epsilon_coefficients_low)?;
        let mut exact: Vec<Complex> = (0..high.len().max(low.len()))
            .map(|i| std::array::from_fn(|j| component(&high, i, j) + component(&low, i, j)))
            .collect();
        while exact.len() > 1 && exact.last().is_some_and(|x| x[0] == 0 && x[1] == 0) {
            exact.pop();
        }
        for i in 0..low.len() {
            for j in 0..2 {
                high_plus_low_diff = high_plus_low_diff.max(low[i][j].to_f64().abs());
            }
        }
        *counts.entry(lines).or_default() += 1;
        if let Some(&id) = known.get(&n) {
            let old = &source[id].weights;
            for i in 0..old.len().max(high.len()) {
                for j in 0..2 {
                    let a = component(old, i, j);
                    let b = component(&high, i, j);
                    let error = (b - a.clone()).to_f64().abs() / (1. + a.to_f64().abs());
                    largest_disagreement = largest_disagreement.max(error);
                }
            }
            present_overlap += 1;
            source[id].weights = exact;
        } else {
            if lines == 8 {
                return Err("new eight-line target absent from supplied physical top graph".into());
            }
            source.push(Source {
                powers: n,
                moment: [0; 3],
                geometry: vec![],
                weights: exact,
            });
        }
    }
    let mut padded_zeros = 0;
    for (n, i) in known {
        if !seen.contains(&n) {
            if source[i].weights.iter().any(|w| w[0] != 0 || w[1] != 0) {
                return Err(
                    "full source omits a nonzero top or independently projected contact row".into(),
                );
            }
            padded_zeros += 1;
        }
    }
    if largest_disagreement > 1e-18 || declared != counts {
        return Err(format!(
            "full-source face checks failed: relative difference {largest_disagreement}, counts {counts:?}"
        ));
    }
    Ok(
        json!({"stored_native_rows":inputs,"by_number_of_physical_lines":counts,"compared_nonzero_independent_face_rows":present_overlap,"independent_face_padding_zeros":padded_zeros,"largest_scaled_high_component_difference":largest_disagreement,"maximum_additive_low_component":high_plus_low_diff,"representation":"Each scalar coefficient is the exact rational sum of its two binary64 components."}),
    )
}
