//! qqlive-core: shared core for qqbar -> t tbar H light-quark-loop (n_l^1) role producers and their combiner
//! under the pp-tth-nl1-v1 interface. It computes no amplitude.
//!
//! * `event`    strict NL1v1 line intake (primary input); fixed mt = 1733/10 GeV, mH = 125 GeV,
//!   h = 1562500/3003289 (exact).
//! * `vectors`  optional import of five four-vectors (GeV) into an NL1v1 line with exact rationalization,
//!   residual and orientation checks (no snapping to known events).
//! * `radical`  exact algebraic momenta c*sqrt(r), exact identities, binary64 rounding proofs.
//! * `realize`  certified binary64 realization + exact orientation / shift checks of the rounded momenta.
//! * `contract` bundled, hash-checked contract and 87-ID / 8-role roster.
//! * `packet`   strict pp-tth-nl1-v1 role-packet parser and renderer.
//! * `sum`      exact-rational summation of a COMPLETE set of role packets.
//! * `groups`   synchronous in-process entry taking the six group callbacks.
//! * `fresh`    frozen construction of fresh physical test events.
//!
//! All arithmetic via Numerica; no lookup of historic values.
pub mod contract;
pub mod event;
pub mod fresh;
pub mod groups;
pub mod packet;
pub mod radical;
pub mod realize;
pub mod round;
pub mod strict;
pub mod sum;
pub mod util;
pub mod vectors;

pub use groups::{GroupCallbacks, GroupFn};

/// Core entry point: realize one NL1v1 event line (with LF). Returns the compact JSON realization report
/// (schema qqlive-core-event-v2) or an error string for invalid / unphysical input.
pub fn evaluate(input: &str) -> Result<String, String> {
    realize::realize_line(input)
}

/// Validate one role packet against an event line; returns a compact JSON summary (never asserts provenance).
pub fn check_packet(event_line: &str, packet: &str) -> Result<String, String> {
    let ev = event::parse_line(event_line)?;
    let p = packet::parse_for_event(packet, &ev.sha256)?;
    let v = serde_json::json!({"schema": "qqlive-core-packet-check-v1", "event_sha256": ev.sha256, "packet_sha256": p.sha256,
        "role": p.role, "n_ids": p.ids.len(), "status_claim": if p.status == packet::Status::Validated {"validated"} else {"diagnostic"},
        "held": p.held, "notes": p.notes, "provenance": "UNTRUSTED payload claims"});
    serde_json::to_string(&v).map_err(|e| e.to_string())
}

/// Sum a complete set of role packets for one event (see `sum`); compact JSON.
pub fn sum(event_line: &str, packets: &[&str]) -> Result<String, String> {
    let r = sum::sum_packets(event_line, packets)?;
    serde_json::to_string(&r.json).map_err(|e| e.to_string())
}

/// Import five four-vectors (strict text format, see `vectors` and docs/vector-input.md) with default options;
/// returns the compact JSON import report whose `event_line` is the NL1v1 line to use.
pub fn from_vectors(input: &str) -> Result<String, String> {
    let r = vectors::from_vectors(input, &vectors::VectorOptions::default())?;
    serde_json::to_string(&r.report).map_err(|e| e.to_string())
}

/// Certified binary64 momenta of an NL1v1 line in the five-vector text format (inverse helper of `from_vectors`).
pub fn to_vectors(event_line: &str) -> Result<String, String> {
    vectors::to_vectors(event_line)
}

/// Run the six group callbacks on one NL1v1 line and return the exact group sum as compact JSON
/// (schema qqlive-core-groups-v1). See `groups::evaluate_groups` for the typed result.
pub fn evaluate_groups(event_line: &str, callbacks: &GroupCallbacks) -> Result<String, String> {
    groups::evaluate_groups(event_line, callbacks).map(|r| r.json)
}
