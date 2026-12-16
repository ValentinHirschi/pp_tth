//! crossline8 CLI: one NL1v1 line on stdin -> one contract JSON object on stdout (production settings).
//! Exit codes: 0 success (status may be "diagnostic"), 2 invalid input, 1 runtime failure. Details on stderr.
use std::io::Read;

fn main() {
    let mut input = String::new();
    if let Err(e) = std::io::stdin().read_to_string(&mut input) {
        eprintln!("error: cannot read stdin: {e}");
        std::process::exit(2);
    }
    let t0 = std::time::Instant::now();
    match crossline8::evaluate_with(&input, &crossline8::Options::production()) {
        Ok(r) => {
            println!("{}", crossline8::to_json(&r));
            for (k, v) in &r.diagnostics {
                eprintln!("{k}: {v}");
            }
            eprintln!("wall_s_after_stdin: {:.3}", t0.elapsed().as_secs_f64());
            if let Ok(k) = crossline8::sys::vmhwm_kib() {
                eprintln!("vmhwm_kib: {k}");
            }
        }
        Err(e) => {
            eprintln!("error: {e}");
            std::process::exit(if e.starts_with("invalid input") { 2 } else { 1 });
        }
    }
}
