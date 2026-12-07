//! Sample the embedded bubble on the gluon of the genuine four-top pentagon.
use pp_tth_reduction::two_loop_nf::pentagon;
use serde_json::Value;
use std::{fs, path::PathBuf};
use symbolica::prelude::Rational;
fn main() -> Result<(), String> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if !(3..=5).contains(&args.len()) {
        return Err(
            "usage: two_loop_pentagon_inner event0-demand event3-demand output.json [gg|qqbar|qqbar-crossed] [inner|outer|outer-signed|fit]"
                .into(),
        );
    }
    let mut events = vec![];
    for path in &args[..2] {
        let doc: Value = serde_json::from_slice(&fs::read(path).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
        let chart: Vec<_> = doc["point"]["coordinates"]
            .as_array()
            .ok_or("missing chart")?
            .iter()
            .map(|r| {
                r.as_str()
                    .ok_or("missing rational")?
                    .parse::<rug::Rational>()
                    .map(Rational::from)
                    .map_err(|_| "invalid rational")
            })
            .collect::<Result<_, _>>()?;
        events.push((
            doc["point"]["id"]
                .as_str()
                .ok_or("missing event ID")?
                .into(),
            chart
                .try_into()
                .map_err(|_| "six external coordinates required")?,
        ));
    }
    let route = match args.get(3).and_then(|r| r.to_str()).unwrap_or("gg") {
        "gg" => pentagon::PentagonRoute::Gg,
        "qqbar" => pentagon::PentagonRoute::Quark,
        "qqbar-crossed" => pentagon::PentagonRoute::QuarkCrossed,
        _ => return Err("expected gg, qqbar or qqbar-crossed".into()),
    };
    let report = match args.get(4).and_then(|r| r.to_str()).unwrap_or("inner") {
        "inner" => pentagon::measure(route, &events)?,
        "outer" => pp_tth_reduction::two_loop_nf::fractional::measure(route, &events)?,
        "outer-signed" => {
            pp_tth_reduction::two_loop_nf::fractional::measure_range(route, &events, -4)?
        }
        "fit" => pp_tth_reduction::two_loop_nf::fractional::fit(route, &events)?,
        _ => return Err("expected inner, outer or fit".into()),
    };
    let out = PathBuf::from(&args[2]);
    let tmp = out.with_extension(format!("tmp-{}", std::process::id()));
    fs::write(
        &tmp,
        serde_json::to_vec_pretty(&report).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    fs::rename(tmp, out).map_err(|e| e.to_string())
}
