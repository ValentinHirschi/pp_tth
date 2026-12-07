//! Reconstruct signed massless five-propagator integrals in D, keeping exact homogeneity in s.
use pp_tth_reduction::two_loop_nf::{Powers, propagator_table};
use serde_json::Value;
use std::{fs, path::PathBuf};
use symbolica::prelude::Rational;
fn main() -> Result<(), String> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 2 {
        return Err("usage: two_loop_massless_targets signed-powers.json output.json".into());
    }
    let doc: Value = serde_json::from_slice(&fs::read(&args[0]).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    let targets: Vec<Powers> = serde_json::from_value(doc.get("targets").unwrap_or(&doc).clone())
        .map_err(|e| e.to_string())?;
    let campaign: Value =
        serde_json::from_str(include_str!("../fixtures/point-table-campaign.json"))
            .map_err(|e| e.to_string())?;
    let mut points = vec![];
    for v in campaign["events"].as_array().ok_or("missing events")? {
        if matches!(v["archive_index"].as_u64(), Some(0) | Some(3)) {
            let sq = v["point"]["coordinates"][1]
                .as_str()
                .ok_or("missing exact s")?
                .parse::<rug::Rational>()
                .map_err(|e| e.to_string())?;
            points.push((
                v["archive_id"].as_str().ok_or("missing event ID")?.into(),
                Rational::from(sq),
            ));
        }
    }
    let report = propagator_table::reconstruct(&targets, &points)?;
    let out = PathBuf::from(&args[1]);
    let tmp = out.with_extension(format!("tmp-{}", std::process::id()));
    fs::write(
        &tmp,
        serde_json::to_vec_pretty(&report).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    fs::rename(tmp, out).map_err(|e| e.to_string())
}
