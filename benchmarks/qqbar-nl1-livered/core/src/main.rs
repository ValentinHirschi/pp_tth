//! qqlive-core CLI. Output on stdout, diagnostics on stderr, exit 2 on invalid input or failure.
//!   qqlive-core realize                                    < event.nl1    event realization report (JSON)
//!   qqlive-core from-vectors [--tol X] [--denominator N] [--line-only] < vectors.p5
//!                                                                         five four-vectors -> NL1v1 (JSON or line)
//!   qqlive-core to-vectors                                 < event.nl1    certified binary64 momenta (vector text)
//!   qqlive-core check-packet EVENT PACKET                                 validate one role packet against an event
//!   qqlive-core sum EVENT PACKET...                                       exact sum of a complete set of role packets
//!   qqlive-core fresh                                                     print the frozen fresh test events
//!   qqlive-core time [--require-single-cpu] FIRST SECOND                  one-process timing: first, then changed event
use std::io::Read;
use std::time::Instant;

const MAX_STDIN: u64 = 1 << 16;

fn read_file(p: &str) -> Result<String, String> {
    let b = std::fs::read(p).map_err(|e| format!("io: {p}: {e}"))?;
    if b.len() > (1 << 20) {
        return Err(format!("io: {p}: too large"));
    }
    String::from_utf8(b).map_err(|_| format!("io: {p}: not UTF-8"))
}

fn read_stdin() -> Result<String, String> {
    let mut b = Vec::new();
    std::io::stdin().take(MAX_STDIN + 1).read_to_end(&mut b).map_err(|e| format!("stdin: {e}"))?;
    if b.len() as u64 > MAX_STDIN {
        return Err("stdin: input too large".into());
    }
    String::from_utf8(b).map_err(|_| "stdin: not UTF-8".to_string())
}

fn proc_status(key: &str) -> String {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| s.lines().find(|l| l.starts_with(key)).map(|l| l[key.len()..].trim().to_string()))
        .unwrap_or_default()
}

fn from_vectors(flags: &[String]) -> Result<String, String> {
    let mut opts = qqlive_core::vectors::VectorOptions::default();
    let (mut tol_set, mut den_set, mut line_only) = (false, false, false);
    let mut i = 0;
    while i < flags.len() {
        match flags[i].as_str() {
            "--tol" if !tol_set && i + 1 < flags.len() => {
                opts.tol = qqlive_core::vectors::VectorOptions::parse_tol(&flags[i + 1])?;
                tol_set = true;
                i += 2;
            }
            "--denominator" if !den_set && i + 1 < flags.len() => {
                opts.denominator = Some(qqlive_core::vectors::VectorOptions::parse_denominator(&flags[i + 1])?);
                den_set = true;
                i += 2;
            }
            "--line-only" if !line_only => {
                line_only = true;
                i += 1;
            }
            f => return Err(format!("from-vectors: unknown, repeated or incomplete option {f:?}")),
        }
    }
    let r = qqlive_core::vectors::from_vectors(&read_stdin()?, &opts)?;
    if line_only {
        Ok(r.line.trim_end_matches('\n').to_string())
    } else {
        serde_json::to_string(&r.report).map_err(|e| e.to_string())
    }
}

fn run(args: &[String]) -> Result<String, String> {
    let cmd = args.first().map(|s| s.as_str()).unwrap_or("");
    match cmd {
        "realize" if args.len() == 1 => qqlive_core::evaluate(&read_stdin()?),
        "from-vectors" => from_vectors(&args[1..]),
        "to-vectors" if args.len() == 1 => qqlive_core::to_vectors(&read_stdin()?).map(|s| s.trim_end_matches('\n').to_string()),
        "check-packet" if args.len() == 3 => qqlive_core::check_packet(&read_file(&args[1])?, &read_file(&args[2])?),
        "sum" if args.len() >= 3 => {
            let ev = read_file(&args[1])?;
            let ps: Vec<String> = args[2..].iter().map(|p| read_file(p)).collect::<Result<_, _>>()?;
            let refs: Vec<&str> = ps.iter().map(|s| s.as_str()).collect();
            qqlive_core::sum(&ev, &refs)
        }
        "fresh" if args.len() == 1 => {
            let mut out = serde_json::Map::new();
            for sp in &qqlive_core::fresh::FRESH {
                out.insert(sp.label.into(), serde_json::Value::String(qqlive_core::fresh::fresh_line(sp)?));
            }
            serde_json::to_string(&out).map_err(|e| e.to_string())
        }
        "time" if args.len() == 3 || (args.len() == 4 && args[1] == "--require-single-cpu") => {
            let single = args.len() == 4;
            let cpus = proc_status("Cpus_allowed_list:");
            let threads = proc_status("Threads:");
            if single && (cpus.contains(',') || cpus.contains('-') || cpus.is_empty()) {
                return Err(format!("time: affinity is not a single CPU ({cpus})"));
            }
            let (a, b) = (read_file(&args[args.len() - 2])?, read_file(&args[args.len() - 1])?);
            if a == b {
                return Err("time: second event must differ from the first".into());
            }
            let t0 = Instant::now();
            let ra = qqlive_core::evaluate(&a)?;
            let t1 = Instant::now();
            let rb = qqlive_core::evaluate(&b)?;
            let t2 = Instant::now();
            let ha = qqlive_core::util::sha_hex(ra.as_bytes());
            let hb = qqlive_core::util::sha_hex(rb.as_bytes());
            let v = serde_json::json!({"schema": "qqlive-core-timing-v1", "cpus_allowed": cpus, "threads_at_start": threads,
                "threads_at_end": proc_status("Threads:"),
                "first_event_ns_incl_contract_load": (t1 - t0).as_nanos() as u64, "warm_changed_event_ns": (t2 - t1).as_nanos() as u64,
                "first_report_sha256": ha, "second_report_sha256": hb});
            serde_json::to_string(&v).map_err(|e| e.to_string())
        }
        _ => Err("usage: qqlive-core realize < EVENT | from-vectors [--tol X] [--denominator N] [--line-only] < VECTORS | to-vectors < EVENT | check-packet EVENT PACKET | sum EVENT PACKET... | fresh | time [--require-single-cpu] FIRST SECOND".into()),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match run(&args) {
        Ok(s) => println!("{s}"),
        Err(e) => {
            eprintln!("qqlive-core: error: {e}");
            std::process::exit(2);
        }
    }
}
