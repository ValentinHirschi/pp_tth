//! CLI: read one event line on stdin (at most 4096 bytes), print the q36 and mixed8 role JSON lines on stdout.
//! A compact diagnostic report (gates, residuals, budgets, timing) goes to stderr.
//! Exit codes: 0 success (packets are always status diagnostic), 2 invalid input, 3 runtime failure.
use std::io::{Read, Write};

fn fail(code: i32, msg: &str) -> ! {
    eprintln!("error: {msg}");
    std::process::exit(code);
}

fn main() {
    let t0 = std::time::Instant::now();
    if std::env::args().len() > 1 {
        fail(2, "usage: nl1q44 < event-line (no arguments)");
    }
    let mut buf = Vec::new();
    let max = nl1q44::live::MAX_LINE;
    if let Err(e) = std::io::stdin().take(max as u64 + 1).read_to_end(&mut buf) {
        fail(2, &format!("stdin: {e}"));
    }
    if buf.len() > max {
        fail(2, &format!("input: longer than {max} bytes"));
    }
    let input = match String::from_utf8(buf) {
        Ok(s) if s.is_ascii() => s,
        _ => fail(2, "input: not ASCII"),
    };
    // validate before the (expensive) setup so invalid input fails fast
    if let Err(e) = nl1q44::validate_event(&input) {
        fail(2, &e);
    }
    let (bundle, ev) = match nl1q44::evaluate_detailed(&input) {
        Ok(x) => x,
        Err(e) => fail(3, &e),
    };
    let mut so = std::io::stdout().lock();
    if so.write_all(bundle.joined().as_bytes()).and_then(|_| so.flush()).is_err() {
        fail(3, "stdout write failed");
    }
    let failed: Vec<&str> = ev.failed_gates().iter().map(|g| g.name.as_str()).collect();
    eprintln!("nl1q44: status diagnostic (permanent); failed gates: {}", if failed.is_empty() { "none".to_string() } else { failed.join("; ") });
    eprintln!("report: {}", ev.report_json());
    let o = |x: Option<f64>| x.map(|v| format!("{v:.3}")).unwrap_or_else(|| "null".into());
    eprintln!(
        "timing: wall_s {:.3} thread_cpu_s {} process_cpu_s {} peak_rss_kib {}",
        t0.elapsed().as_secs_f64(),
        o(nl1q44::thread_cpu_s()),
        o(nl1q44::process_cpu_s()),
        nl1q44::peak_rss_kib().map(|x| x.to_string()).unwrap_or_else(|| "null".into())
    );
}
