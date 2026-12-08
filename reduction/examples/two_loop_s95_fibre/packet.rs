//! Evaluate the persisted all-invariant scalar matrix directly at exact rational coordinates.
use super::{Q, Value, json, outer::Powers};
use std::{collections::BTreeMap, time::Instant};
pub fn digest(rows: &[BTreeMap<Powers, Q>]) -> String {
    let mut h = blake3::Hasher::new();
    for (i, row) in rows.iter().enumerate() {
        h.update(&(i as u32).to_le_bytes());
        h.update(&(row.len() as u32).to_le_bytes());
        for (n, w) in row {
            h.update(&n.map(|v| v as u8));
            let s = w.to_string();
            h.update(&(s.len() as u32).to_le_bytes());
            h.update(s.as_bytes());
        }
    }
    h.finalize().to_hex().to_string()
}
pub fn evaluate(payload: &Value, c: [Q; 6], format_rows: bool) -> Result<Value, String> {
    let start = Instant::now();
    if payload["schema"] != "pp-tth-S95-all-five-tensor-bubble-v1" {
        return Err("unsupported S95 circuit".into());
    }
    let mut values = Vec::<Q>::new();
    for (line, r) in payload["circuit"]
        .as_array()
        .ok_or("missing symbolic circuit")?
        .iter()
        .enumerate()
    {
        let op = r[0].as_str().ok_or("invalid arithmetic instruction")?;
        let index = |j| -> Result<usize, String> {
            let n = r
                .get(j)
                .and_then(Value::as_u64)
                .ok_or("missing arithmetic instruction operand")?;
            usize::try_from(n).map_err(|e| e.to_string())
        };
        let fetch = |j| -> Result<&Q, String> {
            values
                .get(index(j)?)
                .ok_or_else(|| format!("forward circuit reference at {line}"))
        };
        let x = match op {
            "Q" => r[1]
                .as_str()
                .ok_or("invalid rational")?
                .parse::<Q>()
                .map_err(|e| e.to_string())?,
            "var" => c
                .get(index(1)?)
                .ok_or("external variable out of range")?
                .clone(),
            "+" => Q::from(fetch(1)? + fetch(2)?),
            "*" => Q::from(fetch(1)? * fetch(2)?),
            "neg" => -fetch(1)?.clone(),
            "inv" => {
                let z = fetch(1)?;
                if z == &0 {
                    return Err(format!(
                        "exceptional regulator or external Gram pivot at circuit node {line}"
                    ));
                }
                z.clone().recip()
            }
            _ => return Err(format!("unknown arithmetic operator {op}")),
        };
        values.push(x);
    }
    let circuit_s = start.elapsed().as_secs_f64();
    let point = c.each_ref().map(ToString::to_string);
    let mut timings = vec![];
    let mut result = vec![];
    for (tag, labels, entries) in [
        (
            "tensor",
            &payload["outer_powers"],
            &payload["ordered_rows_column_and_expression"],
        ),
        (
            "full_spectator_reduced",
            &payload["fractional_outer"]["ordered_lower_powers_and_two_full_spectators"],
            &payload["fractional_outer"]["composed_rows"],
        ),
    ] {
        let t = Instant::now();
        let labels: Vec<Powers> =
            serde_json::from_value(labels.clone()).map_err(|e| e.to_string())?;
        let mut physical = vec![];
        let mut count = 0;
        let mut output = vec![];
        for r in entries.as_array().ok_or("missing coefficient matrix")? {
            let mut row = BTreeMap::new();
            let mut coords = vec![];
            for el in r.as_array().ok_or("missing integral row")? {
                let j = el[0].as_u64().ok_or("invalid column index")? as usize;
                let k = el[1].as_u64().ok_or("invalid expression index")? as usize;
                let n = *labels.get(j).ok_or("outer power index out of range")?;
                let w = values.get(k).ok_or("expression index out of range")?;
                if w != &0 {
                    if row.insert(n, w.clone()).is_some() {
                        return Err("duplicate signed outer integral".into());
                    }
                    count += 1;
                    if format_rows {
                        coords.push((j, w.to_string()));
                    }
                }
            }
            if format_rows {
                output.push(coords);
            }
            physical.push(row);
        }
        if physical.len()
            != payload["ordered_targets"]
                .as_array()
                .ok_or("missing native source powers")?
                .len()
        {
            return Err("physical source and stored matrix lengths differ".into());
        }
        timings.push(json!({
            "matrix": tag,
            "nonzero": count,
            "targets": physical.len(),
            "ordered_exact_coefficient_blake3": digest(&physical),
            "expansion_and_digest_seconds": t.elapsed().as_secs_f64()
        }));
        if format_rows {
            result.push(json!({"matrix":tag,"outer_powers":labels,"rows":output}));
        }
    }
    Ok(
        json!({
            "schema": "pp-tth-S95-exact-point-replay-v1",
            "coordinates_D_s_t13_t14_t23_t24": point,
            "rationalized_mass_ratio": payload["rationalized_mass_ratio"],
            "circuit_seconds": circuit_s,
            "point_results": timings,
            "expanded_matrices": result,
            "seconds": start.elapsed().as_secs_f64()
        }),
    )
}
