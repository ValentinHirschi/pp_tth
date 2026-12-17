//! nl1q44-group-check EVENT_FILE...
//!
//! For each event line, runs the published qqlive-core combiner `groups::evaluate_groups` with the real nl1q44
//! group adapter `nl1q44::group_q36_mixed8` (called in process, same function type as the core callback) in slot
//! `q36_mixed8` and distinct absent stubs in the five other slots. The core validates slot `q36_mixed8` completely
//! (ASCII, final LF, exact line count, strict parse, role order, roster IDs and hashes, event hash) before it calls
//! the next slot, so the expected outcome is an error naming slot `topline8_topside6` (the channel is incomplete
//! here by design). Negative controls: swapped lines and a single line must be refused in slot `q36_mixed8`. Each
//! line is also checked with `packet::parse_for_event`.
//! One strict JSON object per event on stdout; exit 1 on any unexpected outcome, 2 on usage/IO error.
use qqlive_core::groups::{GroupCallbacks, evaluate_groups};
use qqlive_core::packet::{Status, parse_for_event};

fn real(line: &str) -> Result<String, String> {
    nl1q44::group_q36_mixed8(line)
}
fn swapped(line: &str) -> Result<String, String> {
    let o = nl1q44::group_q36_mixed8(line)?;
    let l: Vec<&str> = o.lines().collect();
    Ok(format!("{}\n{}\n", l.get(1).unwrap_or(&""), l.first().unwrap_or(&"")))
}
fn single(line: &str) -> Result<String, String> {
    let o = nl1q44::group_q36_mixed8(line)?;
    Ok(format!("{}\n", o.lines().next().unwrap_or("")))
}
fn absent_topline(_: &str) -> Result<String, String> {
    Err("absent producer topline8_topside6 (not part of this package)".into())
}
fn absent_q11(_: &str) -> Result<String, String> {
    Err("absent producer q11 (not part of this package)".into())
}
fn absent_triangle(_: &str) -> Result<String, String> {
    Err("absent producer triangle6 (not part of this package)".into())
}
fn absent_penta(_: &str) -> Result<String, String> {
    Err("absent producer penta4 (not part of this package)".into())
}
fn absent_cross(_: &str) -> Result<String, String> {
    Err("absent producer crossline8 (not part of this package)".into())
}
fn cbs(q: fn(&str) -> Result<String, String>) -> GroupCallbacks {
    GroupCallbacks { q36_mixed8: q, topline8_topside6: absent_topline, q11: absent_q11, triangle6: absent_triangle, penta4: absent_penta, crossline8: absent_cross }
}

fn main() {
    let files: Vec<String> = std::env::args().skip(1).collect();
    if files.is_empty() {
        eprintln!("usage: nl1q44-group-check EVENT_FILE...");
        std::process::exit(2);
    }
    let mut code = 0;
    for f in &files {
        let line = std::fs::read_to_string(f).unwrap_or_else(|e| {
            eprintln!("{f}: {e}");
            std::process::exit(2)
        });
        let ev = qqlive_core::event::parse_line(&line);
        let sha = ev.as_ref().map(|e| e.sha256.clone()).unwrap_or_default();
        let out = real(&line);
        let mut parsed = vec![];
        if let Ok(o) = &out {
            for l in o.lines() {
                parsed.push(match parse_for_event(l, &sha) {
                    Ok(p) => serde_json::json!({"role": p.role, "n_ids": p.ids.len(), "status_claim": if p.status == Status::Validated { "validated" } else { "diagnostic" }, "held": p.held}),
                    Err(e) => serde_json::json!({"error": e}),
                });
            }
        }
        let g = evaluate_groups(&line, &cbs(real)).err().unwrap_or_else(|| "unexpected Ok".into());
        let gs = evaluate_groups(&line, &cbs(swapped)).err().unwrap_or_else(|| "unexpected Ok".into());
        let g1 = evaluate_groups(&line, &cbs(single)).err().unwrap_or_else(|| "unexpected Ok".into());
        let slot_ok = g.starts_with("group topline8_topside6: callback failed: absent producer");
        let swap_ok = gs.starts_with("group q36_mixed8");
        let single_ok = g1.starts_with("group q36_mixed8");
        let parse_ok = parsed.len() == 2 && parsed.iter().all(|p| p.get("error").is_none()) && parsed[0]["role"] == "q36" && parsed[1]["role"] == "mixed8";
        let pass = ev.is_ok() && out.is_ok() && slot_ok && swap_ok && single_ok && parse_ok;
        if !pass {
            code = 1;
        }
        println!(
            "{}",
            serde_json::json!({"schema": "nl1q44-group-check-v1", "event_sha256": sha, "core_event_parse": ev.is_ok(), "nl1q44_ok": out.is_ok(),
                "core_parse_for_event": parsed, "slot_q36_mixed8_accepted": slot_ok, "next_slot_error": g, "swapped_refused_in_slot": swap_ok, "swapped_error": gs,
                "single_line_refused_in_slot": single_ok, "single_error": g1, "pass": pass})
        );
    }
    std::process::exit(code);
}
