use pp_tth_reduction::two_loop_nf::{Point, Powers, Sector, measure_targets};
use serde_json::Value;
use std::{fs, path::PathBuf};
use symbolica::prelude::Rational;

fn main() -> Result<(), String> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if !(4..=5).contains(&args.len()) {
        return Err("usage: two_loop_nf bubble-insertion|light-kite|top-kite event0-manifest event3-manifest output.json [signed-targets.json]".into());
    }
    let sector = match args[0].to_str() {
        Some("bubble-insertion") => Sector::BubbleInsertion,
        Some("light-kite") => Sector::Kite { massive: false },
        Some("top-kite") => Sector::Kite { massive: true },
        _ => return Err("unknown sector".into()),
    };
    let mut points = vec![];
    for a in &args[1..3] {
        let d: Value = serde_json::from_slice(&fs::read(a).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
        let chart = d["point"]["coordinates"]
            .as_array()
            .ok_or("missing physical chart")?
            .iter()
            .map(|v| {
                v.as_str()
                    .ok_or("expected rational")?
                    .parse::<rug::Rational>()
                    .map_err(|_| "bad rational")
            })
            .collect::<Result<Vec<_>, _>>()?;
        if chart.len() != 6 {
            return Err("chart needs six coordinates".into());
        }
        // q=pt+pH=p1+p2-ptbar for the dressed top leg; q=p1+p2 for the s-channel gluon.
        let inv = match sector {
            Sector::BubbleInsertion => chart[1].clone() + &chart[3] + &chart[5] - 1,
            Sector::Kite { .. } => chart[1].clone(),
        };
        for dim in ["7/2", "23/5"] {
            points.push(Point {
                label: d["point"]["id"].as_str().ok_or("missing event ID")?.into(),
                dimension: Rational::from(dim.parse::<rug::Rational>().map_err(|e| e.to_string())?),
                invariant: Rational::from(inv.clone()),
            });
        }
    }
    let targets = if let Some(path) = args.get(4) {
        let raw: Value = serde_json::from_slice(&fs::read(path).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
        serde_json::from_value::<Vec<Powers>>(raw.get("targets").unwrap_or(&raw).clone())
            .map_err(|e| e.to_string())?
    } else {
        sector.targets()
    };
    let mut report = measure_targets(sector, &targets, &points, &[2_147_483_647, 1_000_000_007])?;
    report["schema"] = serde_json::json!("pp-tth-two-loop-nf-ibp-v1");
    report["source_pins"] = serde_json::json!({"rustred":"af92d53d7db0a6c53e1b14c98bbce10569c8edd4","symbolica":"394f6e16d97823ac3920e95a5537741a26622dcd"});
    report["target_input"] = serde_json::json!(if args.len() == 5 {
        "supplied signed powers"
    } else {
        "physical corner and dot controls"
    });
    let out = PathBuf::from(&args[3]);
    let tmp = out.with_extension(format!("tmp-{}", std::process::id()));
    fs::write(
        &tmp,
        serde_json::to_vec_pretty(&report).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    fs::rename(tmp, out).map_err(|e| e.to_string())
}
