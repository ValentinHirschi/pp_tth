//! Collect the indexed routed_probe files into a complete transport-ready replay table and timing report.
use serde_json::{Value, json};
use std::{
    collections::BTreeMap,
    fs,
    path::{Path, PathBuf},
};

fn usize_at(row: &Value, key: &str) -> Result<usize, String> {
    usize::try_from(row[key].as_u64().ok_or_else(|| format!("invalid {key}"))?)
        .map_err(|e| e.to_string())
}
fn records(dir: &Path, mode: &str) -> Result<Vec<Value>, String> {
    let path = |i| dir.join(format!("{mode}-{i}.json"));
    let read = |p: PathBuf| -> Result<Value, String> {
        serde_json::from_slice(&fs::read(&p).map_err(|e| format!("{}: {e}", p.display()))?)
            .map_err(|e| e.to_string())
    };
    let total = usize_at(&read(path(0))?, "families_in_inventory")?;
    let mut rows = vec![];
    for i in 0..total {
        let mut r = read(path(i))?;
        if usize_at(&r, "family_index")? != i || usize_at(&r, "families_in_inventory")? != total {
            return Err(format!("family index mismatch for {i}"));
        }
        if mode == "actual"
            && usize_at(&r, "completed_graph_projections")?
                != r["routes"].as_array().ok_or("missing routes")?.len()
        {
            return Err(format!("missing projected diagrams in family {i}"));
        }
        r["mode"] = Value::String(
            if mode == "actual" {
                "actual_projected_numerator"
            } else {
                mode
            }
            .into(),
        );
        let nt = r["targets"].as_array().ok_or("missing targets")?.len();
        let nm = r["masters"].as_array().ok_or("missing masters")?.len();
        let tables = r["tables"].as_array_mut().ok_or("missing tables")?;
        if tables.len() != 4 {
            return Err("expected two events and two primes".into());
        }
        for t in tables {
            if t.get("selection").is_none() {
                t["selection"] = "generic".into();
            }
            let vals = t["values"].as_array().ok_or("invalid table")?;
            if vals.len() != nt
                || vals
                    .iter()
                    .any(|v| v.as_array().is_none_or(|w| w.len() != nm))
            {
                return Err(format!("table shape mismatch in {i}"));
            }
        }
        rows.push(r);
    }
    Ok(rows)
}
fn summary(rows: &[Value]) -> Result<Value, String> {
    let mut channels = BTreeMap::new();
    let mut input = 0;
    let mut targets = 0;
    let mut table_entries = 0;
    let mut candidates = 0;
    let mut selected = 0;
    let mut pivots = 0;
    let mut setup = 0.;
    let mut probes = 0.;
    let mut check = 0.;
    let mut reselected = vec![];
    let mut rank_min = i64::MAX;
    let mut dots_max = 0;
    for r in rows {
        for route in r["routes"].as_array().ok_or("routes")? {
            *channels
                .entry(route[0].as_str().ok_or("channel")?)
                .or_insert(0usize) += 1;
        }
        input += usize_at(r, "physical_or_envelope_targets")?;
        let ns = r["targets"].as_array().ok_or("targets")?;
        for n in ns {
            let powers = n.as_array().ok_or("power array")?;
            for v in powers {
                let p = v.as_i64().ok_or("power")?;
                rank_min = rank_min.min(p);
                dots_max = dots_max.max(p);
            }
        }
        let nm = r["masters"].as_array().ok_or("masters")?.len();
        targets += ns.len();
        table_entries += ns.len() * nm * 4;
        let s = &r["setup"];
        candidates += usize_at(s, "candidate_rows")?;
        selected += usize_at(s, "selected_rows")?;
        pivots += usize_at(s, "closure_pivots")?;
        setup += r["total_setup_seconds"].as_f64().ok_or("setup")?;
        for t in r["tables"].as_array().ok_or("tables")? {
            probes += t["sample_seconds"].as_f64().ok_or("probe")?;
            check += t["independent_pivot_check_seconds"]
                .as_f64()
                .ok_or("check")?;
            if t["selection"] == "reselected_at_rational_point" {
                reselected.push(json!({"family":r["family_index"],"routes":r["routes"],"event":t["point"],"prime":t["prime"]}));
            }
        }
    }
    Ok(
        json!({"unique_routed_families":rows.len(),"channel_graphs":channels,"input_targets":input,"targets_with_stress_controls":targets,"coefficient_entries_checked":table_entries,"min_signed_power":rank_min,"max_positive_power":dots_max,"candidate_rows":candidates,"selected_rows":selected,"closure_pivots":pivots,"setup_wall_seconds_sum":setup,"primary_probe_wall_seconds_sum":probes,"independent_pivot_wall_seconds_sum":check,"point_specific_row_reselections":reselected}),
    )
}
fn main() -> Result<(), String> {
    let mut args = std::env::args_os().skip(1);
    let dir = PathBuf::from(
        args.next()
            .ok_or("expected replay directory, bank path and summary path")?,
    );
    let bank = args.next().ok_or("missing bank output")?;
    let report = args.next().ok_or("missing summary output")?;
    let actual = records(&dir, "actual")?;
    let envelope = records(&dir, "envelope")?;
    let profile = if args.next().is_some_and(|p| p == "--release") {
        "optimized Cargo release, one RustRed worker"
    } else {
        "unoptimized Rust development build, one RustRed worker"
    };
    let reference = args.next();
    if let Some(reference) = &reference {
        let baseline: Value =
            serde_json::from_slice(&fs::read(reference).map_err(|e| e.to_string())?)
                .map_err(|e| e.to_string())?;
        let rows = baseline["families"]
            .as_array()
            .ok_or("reference has no families")?;
        if rows.len() != actual.len() {
            return Err("reference family count differs".into());
        }
        for (data, expected) in actual.iter().zip(rows) {
            for k in [
                "family_index",
                "family",
                "integral_slots",
                "targets",
                "masters",
            ] {
                if data[k] != expected[k] {
                    return Err(format!("reference {k} differs in {}", data["family_index"]));
                }
            }
            for (a, b) in data["tables"].as_array().unwrap().iter().zip(
                expected["tables"]
                    .as_array()
                    .ok_or("reference tables missing")?,
            ) {
                for k in ["prime", "coordinates", "values"] {
                    if a[k] != b[k] {
                        return Err(format!("reference {k} differs in {}", data["family_index"]));
                    }
                }
            }
        }
    }
    let metrics = json!({"schema":1,"profile":profile,"cross_checked_against_committed_bank":reference.is_some(),"modular_sampling":"two physical rational phase-space points, two primes; fresh-pivot replay for every full signed table","native_numerator_demand":summary(&actual)?,"conservative_degree_envelope":summary(&envelope)?});
    fs::write(
        report,
        serde_json::to_string_pretty(&metrics).map_err(|e| e.to_string())? + "\n",
    )
    .map_err(|e| e.to_string())?;
    let doc = json!({"schema":1,"families":actual});
    fs::write(
        bank,
        serde_json::to_string(&doc).map_err(|e| e.to_string())? + "\n",
    )
    .map_err(|e| e.to_string())?;
    Ok(())
}
