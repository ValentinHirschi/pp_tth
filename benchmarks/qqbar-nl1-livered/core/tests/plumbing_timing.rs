//! One-process plumbing timing (ignored by default). Measures the core's own overhead only: vector import,
//! event realization and the group combiner around test-fixture callbacks. It says nothing about the cost of
//! real role producers. Run pinned to one CPU, e.g.
//!   QQLIVE_TIMING_FIRST=a.p5 QQLIVE_TIMING_SECOND=c.p5 taskset -c <cpu> <test binary> --ignored --nocapture --test-threads=1
//! where the vector files come from `qqlive-core to-vectors`.
mod common;
use common::*;
use std::time::Instant;

fn status(key: &str) -> String {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| s.lines().find(|l| l.starts_with(key)).map(|l| l[key.len()..].trim().to_string()))
        .unwrap_or_default()
}

fn stage(text: &str) -> (u64, u64, u64, String) {
    let t0 = Instant::now();
    let v = qqlive_core::vectors::from_vectors(text, &qqlive_core::vectors::VectorOptions::default()).unwrap();
    let t1 = Instant::now();
    let rep = qqlive_core::evaluate(&v.line).unwrap();
    let t2 = Instant::now();
    let g = qqlive_core::groups::evaluate_groups(&v.line, &fixture_callbacks()).unwrap();
    let t3 = Instant::now();
    assert!(!rep.is_empty());
    ((t1 - t0).as_nanos() as u64, (t2 - t1).as_nanos() as u64, (t3 - t2).as_nanos() as u64, g.event_sha256)
}

#[test]
#[ignore]
fn plumbing_timing_one_core() {
    let first = std::fs::read_to_string(std::env::var("QQLIVE_TIMING_FIRST").expect("QQLIVE_TIMING_FIRST")).unwrap();
    let second = std::fs::read_to_string(std::env::var("QQLIVE_TIMING_SECOND").expect("QQLIVE_TIMING_SECOND")).unwrap();
    assert_ne!(first, second, "second input must be a changed event");
    let cpus = status("Cpus_allowed_list:");
    let threads0 = status("Threads:");
    let cold = stage(&first);
    let warm = stage(&second);
    assert_ne!(cold.3, warm.3);
    // further alternating changed events (warm), median per stage
    let mut runs: Vec<(u64, u64, u64)> = Vec::new();
    for i in 0..20 {
        let r = stage(if i % 2 == 0 { &first } else { &second });
        runs.push((r.0, r.1, r.2));
    }
    let med = |f: &dyn Fn(&(u64, u64, u64)) -> u64| {
        let mut v: Vec<u64> = runs.iter().map(f).collect();
        v.sort();
        v[v.len() / 2]
    };
    // fixture callbacks alone (warm), to separate their cost from the combiner
    let line = qqlive_core::vectors::from_vectors(&second, &Default::default()).unwrap().line;
    let cb = fixture_callbacks();
    let t0 = Instant::now();
    for f in [cb.q36_mixed8, cb.topline8_topside6, cb.q11, cb.triangle6, cb.penta4, cb.crossline8] {
        f(&line).unwrap();
    }
    let fixture_ns = t0.elapsed().as_nanos() as u64;
    let j = serde_json::json!({
        "schema": "qqlive-core-plumbing-timing-v1",
        "cpus_allowed": cpus, "threads_at_start": threads0, "threads_at_end": status("Threads:"),
        "scope": "core plumbing only (vector import, realization, combiner around test-fixture callbacks); no amplitude cost",
        "first_cold_ns": {"from_vectors": cold.0, "evaluate": cold.1, "evaluate_groups": cold.2, "total": cold.0 + cold.1 + cold.2},
        "second_changed_warm_ns": {"from_vectors": warm.0, "evaluate": warm.1, "evaluate_groups": warm.2, "total": warm.0 + warm.1 + warm.2},
        "alternating_changed_warm_median_ns_20": {"from_vectors": med(&|r| r.0), "evaluate": med(&|r| r.1), "evaluate_groups": med(&|r| r.2)},
        "fixture_callbacks_only_warm_ns": fixture_ns,
    });
    println!("TIMING_JSON {}", serde_json::to_string(&j).unwrap());
}
