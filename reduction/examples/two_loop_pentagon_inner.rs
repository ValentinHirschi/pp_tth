//! Sample the embedded bubble on the gluon of the genuine four-top pentagon.
use pp_tth_reduction::two_loop_nf::pentagon;
use serde_json::Value;
use std::{fs, path::PathBuf};
use symbolica::prelude::Rational;
fn main() -> Result<(), String> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if !(3..=6).contains(&args.len()) {
        return Err(
            "usage: two_loop_pentagon_inner event0-demand event3-demand output.json [gg|qqbar|qqbar-crossed|d0409-95] [inner|outer|outer-signed|fit] [signed-floor]"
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
        "d0409-95" => pentagon::PentagonRoute::D0409Paper95,
        _ => return Err("unknown pentagon route".into()),
    };
    let mode = args.get(4).and_then(|r| r.to_str()).unwrap_or("inner");
    if args.len() == 6 && mode != "outer-signed" {
        return Err("a signed central-power floor requires outer-signed mode".into());
    }
    let report = match mode {
        "inner" => pentagon::measure(route, &events)?,
        "outer" => pp_tth_reduction::two_loop_nf::fractional::measure(route, &events)?,
        "outer-signed" => {
            let floor = args
                .get(5)
                .map(|s| {
                    s.to_str()
                        .ok_or("invalid central-power floor")?
                        .parse::<i16>()
                        .map_err(|_| "invalid central-power floor")
                })
                .transpose()?
                .unwrap_or(-4);
            pp_tth_reduction::two_loop_nf::fractional::measure_range(route, &events, floor)?
        }
        "fit" => pp_tth_reduction::two_loop_nf::fractional::fit(route, &events)?,
        _ => return Err("expected inner, outer, outer-signed or fit".into()),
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
