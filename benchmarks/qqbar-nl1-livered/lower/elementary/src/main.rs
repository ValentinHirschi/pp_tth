//! CLI: read one NL1v1 event line on stdin, print canonical JSON of the elementary cells on stdout.
//!
//!   qqbar-elementary [--keys 0,1,...] [--max-order N]            one event from stdin
//!   qqbar-elementary --batch [--keys ...] [--max-order N]        one event per stdin line, timing on stderr
//!   qqbar-elementary --chart H S T13 T14 T23 T24 [--keys ...]    exact coordinate chart (no stdin)
//!
//! Exit status: 0 validated or diagnostic, 1 invalid input or usage, 3 a key failed its checks.
use qqbar_elementary::{event, keys, Context, MAX_ORDER};
use std::io::Read;
use std::time::Instant;

/// CPU time of this process in seconds (Linux schedstat, nanoseconds), if available.
fn cpu_s() -> Option<f64> {
    let s = std::fs::read_to_string("/proc/self/schedstat").ok()?;
    let ns: f64 = s.split_whitespace().next()?.parse().ok()?;
    Some(ns * 1e-9)
}

fn parse_keys(s: &str) -> Result<Vec<usize>, String> {
    s.split(',').map(|t| t.parse::<usize>().map_err(|_| format!("bad key {t:?}"))).collect()
}

fn run() -> Result<i32, String> {
    let t0 = Instant::now();
    let c0 = cpu_s();
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut keys_req: Vec<usize> = keys::ALL_KEYS.to_vec();
    let mut max_order = MAX_ORDER;
    let mut batch = false;
    let mut chart: Option<Vec<String>> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--keys" => {
                i += 1;
                keys_req = parse_keys(args.get(i).ok_or("--keys needs a value")?)?;
            }
            "--max-order" => {
                i += 1;
                max_order = args.get(i).ok_or("--max-order needs a value")?.parse::<i32>().map_err(|_| "bad --max-order")?;
            }
            "--batch" => batch = true,
            "--chart" => {
                let v: Vec<String> = args.get(i + 1..i + 7).ok_or("--chart needs 6 rationals")?.to_vec();
                i += 6;
                chart = Some(v);
            }
            a => return Err(format!("unknown argument {a:?}")),
        }
        i += 1;
    }
    let ctx = Context::new();
    let setup_wall = t0.elapsed().as_secs_f64();
    let mut worst = 0;
    let mut emit = |ev: Result<qqbar_elementary::Evaluation, String>, ts: Instant, cs: Option<f64>, n: usize| -> Result<(), String> {
        let ev = ev?;
        println!("{}", ev.to_json());
        if ev.status == "failed" {
            worst = 3;
            eprintln!("failed: {}", ev.issues.join("; "));
        }
        if batch {
            let cpu = match (cs, cpu_s()) {
                (Some(a), Some(b)) => format!("{:.6}", b - a),
                _ => "null".into(),
            };
            eprintln!(
                "{{\"timing\":\"event\",\"index\":{n},\"event_sha256\":\"{}\",\"status\":\"{}\",\"wall_s\":{:.6},\"cpu_s\":{cpu}}}",
                ev.event_sha256,
                ev.status,
                ts.elapsed().as_secs_f64()
            );
        }
        Ok(())
    };
    if let Some(v) = chart {
        let r: Result<Vec<_>, _> = v.iter().map(|t| qqbar_elementary::util::parse_reduced_rat(t)).collect();
        let r = r?;
        let ev = event::chart(r[0].clone(), [r[1].clone(), r[2].clone(), r[3].clone(), r[4].clone(), r[5].clone()])?;
        let ts = Instant::now();
        let cs = cpu_s();
        emit(ctx.evaluate_event(&ev, &keys_req, max_order), ts, cs, 0)?;
    } else {
        let mut input = String::new();
        std::io::stdin().read_to_string(&mut input).map_err(|e| format!("stdin: {e}"))?;
        if batch {
            let mut n = 0;
            for line in input.split_inclusive('\n') {
                let ts = Instant::now();
                let cs = cpu_s();
                emit(ctx.evaluate_line(line, &keys_req, max_order), ts, cs, n)?;
                n += 1;
            }
        } else {
            let ts = Instant::now();
            let cs = cpu_s();
            emit(ctx.evaluate_line(&input, &keys_req, max_order), ts, cs, 0)?;
        }
    }
    if batch {
        let cpu = match (c0, cpu_s()) {
            (Some(a), Some(b)) => format!("{:.6}", b - a),
            _ => "null".into(),
        };
        eprintln!(
            "{{\"timing\":\"process\",\"context_setup_wall_s\":{setup_wall:.6},\"total_wall_s\":{:.6},\"total_cpu_s\":{cpu}}}",
            t0.elapsed().as_secs_f64()
        );
    }
    Ok(worst)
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
