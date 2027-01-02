//! `factor-live FOLDER[,FOLDER...] EVENT.json OUT.json [threads=N] [second] [step=1/N]`: all
//! graphs of one or more packages at an event (`invariants`, `mh2`, `mt`), one line for every power of N.
use factor_live::{Event, Options, Package, fp};
use serde_json::{Value, json};

fn main() {
    if let Err(error) = run() {
        eprintln!("factor-live: {error}");
        std::process::exit(1);
    }
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    let [folder, event, out, rest @ ..] = &arguments[..] else {
        return Err("usage: factor-live FOLDER EVENT.json OUT.json [threads=N] [second] [step=1/N]".into());
    };
    let event: Value = serde_json::from_slice(&std::fs::read(event)?)?;
    let text = |v: &Value| v.as_str().map(String::from).ok_or("the numbers of an event are strings");
    let mut invariants: [String; 5] = Default::default();
    for (i, x) in invariants.iter_mut().enumerate() {
        *x = text(&event["invariants"][i])?;
    }
    let event = Event { invariants, higgs_mass_squared: text(&event["mh2"])?, top_mass: text(&event["mt"])? };
    let mut options = Options::default();
    for argument in rest {
        match argument.split_once('=') {
            Some(("threads", n)) => options.threads = n.parse()?,
            Some(("step", step)) => options.eps_step = step.into(),
            None if argument == "second" => options.second_calculation = true,
            _ => return Err(format!("unknown argument {argument:?}").into()),
        }
    }
    let begin = std::time::Instant::now();
    let mut folders = folder.split(',').map(Package::load);
    let first = folders.next().ok_or("no folder")??;
    let package = folders.try_fold(first, |sum, next| sum.join(next?))?;
    let loading = begin.elapsed().as_secs_f64();
    let (values, timing) = package.evaluate(&event, &options)?;
    let lines = values.iter().map(|v| {
        json!({
            "graph": v.graph,
            "heavy_loops": v.top_loops,
            "light_loops": v.light_loops,
            "power_of_n": v.power_of_n,
            "born_order": v.born_order,
            "values": v.values.iter().map(|x| [fp::dec(x.re, 30), fp::dec(x.im, 30)]).collect::<Vec<_>>(),
            "errors": v.errors,
        })
    });
    let lines: Vec<Value> = lines.collect();
    std::fs::write(out, serde_json::to_vec(&lines)?)?;
    println!("{} lines; seconds: loading {loading:.2}, {timing:.2?}", lines.len());
    Ok(())
}
