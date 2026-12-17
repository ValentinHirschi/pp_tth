//! qqlive-lower CLI (one event per process unless --sequence).
//!   qqlive-lower                  read one NL1v1 line on stdin, print the strict JSON object on stdout
//!   qqlive-lower --sequence DIR   evaluate every stdin line in one process (setup once): DIR/<n>.json (strict
//!                                 output), DIR/<n>.controls.json (separate validation controls), DIR/timing.json
//!   qqlive-lower --calibrate DIR  historical one-loop calibration (committed nearby2 table) to DIR/calibration.json
//!   --heavy-direct                closed-top masters by direct RustFlow AMF (default: gather from the transport)
//! The epsilon-shear demand is always generated in-process; there is no option to read external master cells.
//! Exit codes: 0 success; 2 invalid arguments or input (nothing evaluated); 1 refused or failed evaluation,
//! control failure, or I/O error (no partial stdout object).
use std::io::{Read, Write};
use std::os::unix::fs::OpenOptionsExt;

fn write_new(path: &std::path::Path, s: &str) -> Result<(), String> {
    let mut f = std::fs::OpenOptions::new().write(true).create_new(true).mode(0o600).open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    f.write_all(s.as_bytes()).map_err(|e| e.to_string())
}

struct Cli {
    mode: Option<(String, String)>,
    opt: qqlive_lower::lower::Options,
}

fn parse_args(args: &[String]) -> Result<Cli, String> {
    let mut mode = None;
    let mut heavy_direct = false;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--sequence" | "--calibrate" if mode.is_none() => {
                let d = args.get(i + 1).ok_or(format!("{} DIR", args[i]))?;
                if d.starts_with("--") || d.is_empty() {
                    return Err(format!("{} DIR", args[i]));
                }
                mode = Some((args[i].clone(), d.clone()));
                i += 2;
            }
            "--heavy-direct" if !heavy_direct => {
                heavy_direct = true;
                i += 1;
            }
            a => return Err(format!("unknown, repeated or extra argument {a:?}")),
        }
    }
    if matches!(&mode, Some((m, _)) if m == "--calibrate") && heavy_direct {
        return Err("--calibrate takes no other options".into());
    }
    Ok(Cli { mode, opt: qqlive_lower::lower::Options { heavy_direct } })
}

fn run() -> Result<i32, String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let cli = match parse_args(&args) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("invalid arguments: {e}");
            return Ok(2);
        }
    };
    let mut input = String::new();
    match cli.mode.as_ref().map(|(m, d)| (m.as_str(), d.clone())) {
        None => {
            std::io::stdin().read_to_string(&mut input).map_err(|e| e.to_string())?;
            if let Err(e) = qqlive_lower::event::parse_line(&input) {
                eprintln!("invalid input: {e}");
                return Ok(2);
            }
            let ctx = qqlive_lower::Context::with_options(cli.opt.clone())?;
            let (out, stages, _, ev) = ctx.evaluate_detailed(&input)?;
            eprintln!("{}", serde_json::json!({"qqlive_lower_timing": stages, "context_setup_s": ctx.setup_seconds(), "event_sha256": ev.line_sha256}));
            let mut so = std::io::stdout().lock();
            so.write_all(format!("{out}\n").as_bytes()).and_then(|_| so.flush()).map_err(|e| format!("stdout: {e}"))?;
            Ok(0)
        }
        Some(("--sequence", d)) => {
            let dir = std::path::PathBuf::from(d);
            std::io::stdin().read_to_string(&mut input).map_err(|e| e.to_string())?;
            if input.is_empty() {
                eprintln!("invalid input: no event lines");
                return Ok(2);
            }
            std::fs::create_dir(&dir).map_err(|e| format!("{}: {e} (must be new)", dir.display()))?;
            let mut timing = vec![];
            let process_t0 = std::time::Instant::now();
            let cpu0 = qqlive_lower::support::cpu_seconds();
            let ctx = qqlive_lower::Context::with_options(cli.opt.clone())?;
            let mut control_errors = 0;
            for (n, line) in input.split_inclusive('\n').enumerate() {
                let t0 = std::time::Instant::now();
                let c0 = qqlive_lower::support::cpu_seconds();
                match ctx.evaluate_detailed(line) {
                    Ok((out, stages, comp, ev)) => {
                        let wall = t0.elapsed().as_secs_f64();
                        let cpu = qqlive_lower::support::cpu_seconds() - c0;
                        write_new(&dir.join(format!("{n}.json")), &format!("{out}\n"))?;
                        let t1 = std::time::Instant::now();
                        let mut ctl = qqlive_lower::controls::controls(&ev, &comp).unwrap_or_else(|e| serde_json::json!({"error": e}));
                        ctl["parity"] = qqlive_lower::controls::parity(&ev, &comp).unwrap_or_else(|e| serde_json::json!({"error": e}));
                        if ctl.get("error").is_some() || ctl["parity"].get("error").is_some() {
                            control_errors += 1;
                        }
                        let cw = t1.elapsed().as_secs_f64();
                        write_new(&dir.join(format!("{n}.controls.json")), &serde_json::to_string_pretty(&ctl).map_err(|e| e.to_string())?)?;
                        timing.push(serde_json::json!({"n": n, "event_sha256": ev.line_sha256, "evaluate_wall_s": wall, "evaluate_cpu_s": cpu, "stages": stages,
                            "controls_wall_s": cw, "process_wall_s_at_end": process_t0.elapsed().as_secs_f64()}));
                    }
                    Err(e) => {
                        timing.push(serde_json::json!({"n": n, "error": e, "wall_s": t0.elapsed().as_secs_f64()}));
                        write_new(&dir.join(format!("{n}.error.txt")), &e)?;
                    }
                }
            }
            let errors = timing.iter().filter(|t| t.get("error").is_some()).count();
            let doc = serde_json::json!({"events": timing, "context_setup_s": ctx.setup_seconds(), "process_wall_s": process_t0.elapsed().as_secs_f64(),
                "process_cpu_s": qqlive_lower::support::cpu_seconds() - cpu0, "options": {"heavy_direct": cli.opt.heavy_direct, "elementary_in_process": true},
                "event_errors": errors, "control_errors": control_errors});
            write_new(&dir.join("timing.json"), &serde_json::to_string_pretty(&doc).map_err(|e| e.to_string())?)?;
            Ok(if errors == 0 && control_errors == 0 { 0 } else { 1 })
        }
        Some(("--calibrate", d)) => {
            let dir = std::path::PathBuf::from(d);
            std::fs::create_dir(&dir).map_err(|e| format!("{}: {e} (must be new)", dir.display()))?;
            let t0 = std::time::Instant::now();
            let mut v = qqlive_lower::controls::nearby2_calibration()?;
            v["wall_s"] = serde_json::json!(t0.elapsed().as_secs_f64());
            write_new(&dir.join("calibration.json"), &serde_json::to_string_pretty(&v).map_err(|e| e.to_string())?)?;
            Ok(0)
        }
        Some((a, _)) => Err(format!("unknown mode {a}")),
    }
}

fn main() {
    match run() {
        Ok(code) => std::process::exit(code),
        Err(e) => {
            eprintln!("error: {e}");
            std::process::exit(1);
        }
    }
}
