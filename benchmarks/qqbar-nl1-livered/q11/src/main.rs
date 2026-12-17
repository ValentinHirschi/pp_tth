//! hepkit-q11 CLI: read one NL1v1 event line on stdin, print one JSON object on stdout.
//! Same validation and evaluation path as the library (`check_input`, then `Q11::evaluate_full` with the production
//! schedule, which is what `evaluate` runs). `--verbose` writes the full diagnostics JSON to stderr.
//! Exit codes: 0 ok, 2 invalid input or usage, 1 runtime failure or any failed/missing internal gate. stdout is empty
//! unless the exit code is 0. Test hook (fail direction only, sr27-BB): HEPKIT_Q11_TEST_FORCE_GATE_FAIL=<gate key>
//! forces that gate to fail; an unknown key is a usage error (exit 2).
use std::io::Read;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.iter().any(|a| a == "--help" || a == "-h") {
        println!("usage: hepkit-q11 [--verbose] < event-line   (one ASCII line 'NL1v1 s t13 t14 t23 t24 orientation' + LF)");
        return;
    }
    let verbose = args.iter().any(|a| a == "--verbose");
    if args.iter().any(|a| a != "--verbose") {
        eprintln!("ERROR usage: hepkit-q11 [--verbose] < event-line");
        std::process::exit(2);
    }
    let mut buf = Vec::new();
    let limit = hepkit_q11::MAX_INPUT_BYTES as u64 + 1;
    if std::io::stdin().take(limit).read_to_end(&mut buf).is_err() {
        eprintln!("ERROR invalid input: cannot read stdin");
        std::process::exit(2);
    }
    if buf.len() > hepkit_q11::MAX_INPUT_BYTES {
        eprintln!("ERROR invalid input: input longer than {} bytes", hepkit_q11::MAX_INPUT_BYTES);
        std::process::exit(2);
    }
    let input = match String::from_utf8(buf) {
        Ok(s) => s,
        Err(_) => {
            eprintln!("ERROR invalid input: input is not ASCII");
            std::process::exit(2);
        }
    };
    if let Err(e) = hepkit_q11::check_input(&input) {
        eprintln!("ERROR invalid input: {e}");
        std::process::exit(2);
    }
    if let Some(g) = std::env::var_os("HEPKIT_Q11_TEST_FORCE_GATE_FAIL") {
        let g = g.to_string_lossy().to_string();
        if let Err(e) = hepkit_q11::test_force_gate_failure(Some(&g)) {
            eprintln!("ERROR usage: HEPKIT_Q11_TEST_FORCE_GATE_FAIL: {e}");
            std::process::exit(2);
        }
        eprintln!("WARNING test hook: gate {g} forced to fail");
    }
    let q = hepkit_q11::Q11::setup();
    match q.evaluate_raw(&input) {
        Ok(r) if r.line.is_none() => {
            // fail closed: no value is released when any implemented gate fails or is missing (stdout stays empty)
            eprintln!("{}", serde_json::json!({"all_internal_gates_pass": false, "failed_gates": r.failed_gates, "gates": r.diagnostics["gates"]}));
            eprintln!("ERROR runtime: {}; no value released", r.verdict_error.unwrap_or_default());
            std::process::exit(1);
        }
        Ok(r) => {
            let (line, diag) = (r.line.unwrap_or_default(), r.diagnostics);
            println!("{line}");
            if verbose {
                eprintln!("{}", serde_json::to_string(&diag).unwrap_or_default());
            } else {
                eprintln!("{}", serde_json::json!({"all_internal_gates_pass": diag["all_internal_gates_pass"], "seconds": diag["seconds"]}));
            }
        }
        Err(e) => {
            eprintln!("ERROR runtime: {e}");
            std::process::exit(1);
        }
    }
}
