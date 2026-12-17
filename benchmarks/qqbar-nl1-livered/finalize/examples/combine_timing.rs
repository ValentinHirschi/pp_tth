//! Finalizer overhead on one core (producers are not timed).
//!
//!   cargo run --release --locked --example combine_timing -- EVENT_FILE LOWER_FILE [EVENT_FILE LOWER_FILE ...]
//!
//! Each LOWER_FILE is an offline `qqlive-lower/1` record written by the lower producer for the EVENT_FILE line
//! (labelled untrusted by the finalizer). Role packets are LABELLED TEST FIXTURES (hash-derived decimals, not physics)
//! prepared before timing, so only the combination path is measured: event parse and exact realization, packet checks
//! and exact sum, strict lower intake, combination and JSON serialization. The pairs are processed in the order
//! given (first incl one-time setup, then changed events / repeats). Prints one JSON object.
//!
//! Platform: thread CPU time is read with `clock_gettime(CLOCK_THREAD_CPUTIME_ID = 3)` on 64-bit Linux only (64-bit
//! `timespec`); the return code is checked. Elsewhere, or on a failed call, `thread_cpu_s` is null (wall time only).
use qqlive_core::packet::{Status, render_packet};
use qqlive_core::util::sha_hex;
use std::time::Instant;

#[cfg(all(target_os = "linux", target_pointer_width = "64"))]
unsafe extern "C" {
    fn clock_gettime(clk: i32, ts: *mut [i64; 2]) -> i32;
}
#[cfg(all(target_os = "linux", target_pointer_width = "64"))]
fn thread_cpu() -> Option<f64> {
    let mut ts = [0i64; 2];
    let rc = unsafe { clock_gettime(3, &mut ts) }; // CLOCK_THREAD_CPUTIME_ID
    (rc == 0).then(|| ts[0] as f64 + ts[1] as f64 * 1e-9)
}
#[cfg(not(all(target_os = "linux", target_pointer_width = "64")))]
fn thread_cpu() -> Option<f64> {
    None
}
const ROLES: [&str; 8] = ["crossline8", "mixed8", "penta4", "q11", "q36", "topline8", "topside6", "triangle6"];
fn packets(l: &str) -> Vec<String> {
    let sha = sha_hex(l.as_bytes());
    ROLES
        .iter()
        .map(|r| {
            let h = sha_hex(format!("{sha}:{r}").as_bytes());
            let g: Vec<u32> = h.chars().map(|c| c.to_digit(16).unwrap()).collect();
            let c: [[Option<String>; 4]; 5] = std::array::from_fn(|k| {
                let b = &g[k * 12..k * 12 + 12];
                [Some(format!("{}.{}{}e{}", b[1] % 9 + 1, b[2], b[3], k as i64 - 12)), Some(format!("-{}.{}e{}", b[7] % 9 + 1, b[8], k as i64 - 13)), Some("1e-17".into()), Some("1e-18".into())]
            });
            render_packet(&sha, r, "TEST FIXTURE: timing only, not physics", Status::Diagnostic, &[], &c).unwrap()
        })
        .collect()
}
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a.is_empty() || a.len() % 2 != 0 {
        eprintln!("usage: combine_timing EVENT_FILE LOWER_FILE [EVENT_FILE LOWER_FILE ...]");
        std::process::exit(2);
    }
    let rd = |p: &str| std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{p}: {e}"));
    let ev: Vec<(String, String)> = a.chunks(2).map(|c| (rd(&c[0]), rd(&c[1]))).collect();
    let ps: Vec<Vec<String>> = ev.iter().map(|(l, _)| packets(l)).collect();
    let mut out = vec![];
    for (i, (l, lo)) in ev.iter().enumerate() {
        let r: Vec<&str> = ps[i].iter().map(String::as_str).collect();
        let (t0, c0) = (Instant::now(), thread_cpu());
        let res = qqlive_finalize::finalize_untrusted_offline(l, &r, lo).and_then(|f| serde_json::to_string(&f.json).map_err(|e| e.to_string()));
        let (w, c) = (t0.elapsed().as_secs_f64(), thread_cpu().zip(c0).map(|(c1, c0)| c1 - c0));
        let (ok, sha) = match &res {
            Ok(s) => (true, sha_hex(s.as_bytes())),
            Err(e) => (false, e.clone()),
        };
        out.push(serde_json::json!({"step": i, "event_sha256": sha_hex(l.as_bytes()), "wall_s": w, "thread_cpu_s": c, "ok": ok, "output_sha256_or_error": sha}));
    }
    println!("{}", serde_json::json!({"what": "finalizer combination overhead only; fixture packets; producers not included", "steps": out}));
}
