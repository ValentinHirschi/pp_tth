//! qqlive-finalize: event-generic finalizer for q qbar -> t tbar H, light-quark loop (n_l^1), interface
//! pp-tth-nl1-v1. For ONE physical NL1v1 event it combines
//!   * the eight role packets (complex bare 2<B|M2>, strictly checked by qqlive-core), and
//!   * one lower-order record of schema `qqlive-lower/1` (lower package `benchmarks/qqbar-nl1-livered/lower`),
//! into the complex bare and UV-renormalised two-loop interference, the pole coefficients T of the lower record with
//! signed residuals, Becher-Neubert subtracted H, bare and renormalised Laurent double virtual with the n_l^1
//! one-loop squares, and the finite hard result Re H[eps^0] + hard cross (cross exactly once).
//!
//! It evaluates no diagram, master integral, amplitude, UV constant or anomalous dimension: every physics input
//! comes from the packets and the lower record. Arithmetic is exact (rationals of the input decimals). Nothing is
//! validated: results are `complete_diagnostic` (fresh lower callback) or `untrusted_offline_diagnostic` (offline
//! record); an incomplete packet set or an unavailable output is refused, never filled.
//!
//! Entry points (module `qqlower`, re-exported here):
//! * `finalize_fresh(line, packets, &lower_cb)` and `finalize_groups_fresh(line, &GroupCallbacks, &lower_cb)`:
//!   production; the lower callback is called once with exactly `line` and its record is bound to that line;
//! * `finalize_untrusted_offline(line, packets, record)` and `check_untrusted_offline(line, record)`: an offline
//!   record (for example a file written by the producer CLI), labelled untrusted, never a production result.
//!
//! Every packet text must be one JSON line (optionally LF-terminated, no CR, no other LF, no surrounding whitespace),
//! the frame qqlive-core uses for group outputs. Packet methods, issues, holds and notes and the qqlive-core role
//! records and trust warnings are carried into the output verbatim; payload claims are never upgraded.
pub mod assemble;
pub mod frozen;
pub mod lower;
pub mod q;
pub mod qqlower;
pub mod refcheck;

pub use assemble::Finalized;
pub use qqlower::{check_untrusted_offline, finalize_fresh, finalize_groups_fresh, finalize_untrusted_offline, parse_qqlive_lower};
use qqlive_core::groups::GroupCallbacks;
use qqlive_core::packet::{RolePacket, parse_for_event};
use qqlive_core::util::rstr;
use serde_json::{Value, json};

/// Lower-order producer callback: receives the exact NL1v1 line (with LF), returns one `qqlive-lower/1` record.
/// With the lower package: `&|l: &str| qqlive_lower::evaluate(l)` (or a reused `qqlive_lower::Context`).
pub type LowerCallback<'a> = &'a dyn Fn(&str) -> Result<String, String>;

pub const STATUS_COMPLETE: &str = "complete_diagnostic";
/// Finalizer-level statement about qqlive-core reports (both entry paths).
pub const CORE_TRUST: &str = "UNAUTHENTICATED: qqlive-core checks structure, roster, event binding and exact sums only; packet statuses, methods, issues and numbers are payload claims, authenticated by nothing (complete_unauthenticated or complete_validated_by_payload_claims are not validations)";

/// One-line frame of every packet text (no CR, at most one terminating LF, no other LF, no surrounding whitespace).
fn packet_frames(packets: &[&str]) -> Result<(), String> {
    for (i, p) in packets.iter().enumerate() {
        qqlower::one_line_frame(p, &format!("packet input #{i}"), false)?;
    }
    Ok(())
}

fn core_withhold(f: &mut Finalized, entry: &str, status: &str) {
    let w = format!("qqlive-core {entry} status {status}: payload claims, not authenticated (not a validation)");
    f.withhold.push(w.clone());
    if let Some(a) = f.json["withhold_validation"].as_array_mut() {
        a.push(Value::String(w));
    }
}

fn cross_check(f: &Finalized, values: &[[numerica::domains::rational::Rational; 2]; 5]) -> Result<(), String> {
    for k in 0..5 {
        for (p, c) in [(0, &f.bare[k].re), (1, &f.bare[k].im)] {
            if c.v.as_ref() != Some(&values[k][p]) {
                return Err(format!("finalize: internal: exact total differs from the qqlive-core sum at eps^{} part {p}", k as i32 - 4));
            }
        }
    }
    Ok(())
}

fn require_complete(f: Finalized) -> Result<Finalized, String> {
    if f.status != STATUS_COMPLETE {
        return Err("finalize: some outputs unavailable (refused; nothing is zero-filled)".into());
    }
    Ok(f)
}

/// Packets (exactly the eight roles, any order) + an already parsed, fully populated lower bound to this event.
pub(crate) fn finalize_parsed(event_line: &str, packets: &[&str], lower: lower::Lower) -> Result<Finalized, String> {
    let ev = qqlive_core::event::parse_line(event_line)?;
    if lower.event_sha256 != ev.sha256 {
        return Err(format!("lower: wrong event (record {} vs event {})", lower.event_sha256, ev.sha256));
    }
    lower.require_full()?;
    packet_frames(packets)?;
    // qqlive-core: event parse + exact realization + complete, non-overlapping, roster-bound packet set
    let core = qqlive_core::sum::sum_packets(event_line, packets)?;
    let parsed: Vec<RolePacket> = packets.iter().map(|t| parse_for_event(t, &ev.sha256)).collect::<Result<_, _>>()?;
    let exact = &core.json["exact_eps_m4_to_0"];
    let cj = &core.json;
    let report = json!({"entry": "qqlive_core::sum::sum_packets", "schema": cj["schema"], "status": cj["status"], "complete": cj["complete"],
        "provenance": cj["provenance"], "validation": cj["validation"], "core_trust": CORE_TRUST, "held": cj["held"], "roles": cj["roles"],
        "event_realization_checks": cj["event_realization_checks"], "n_ids": cj["n_ids"]});
    let core_status = cj["status"].as_str().unwrap_or("unknown").to_string();
    let mut f = assemble::combine(&ev.sha256, event_line, &parsed, &lower, report)?;
    core_withhold(&mut f, "sum", &core_status);
    for k in 0..5 {
        for (p, c) in [(0, &f.bare[k].re), (1, &f.bare[k].im)] {
            if exact[k][p]["value"].as_str() != c.v.as_ref().map(rstr).as_deref() {
                return Err(format!("finalize: internal: exact total differs from the qqlive-core sum at eps^{} part {p}", k as i32 - 4));
            }
        }
    }
    require_complete(f)
}

/// The six group producers in process (qqlive-core GroupCallbacks) + an already parsed lower bound to this event.
pub(crate) fn finalize_groups_parsed(event_line: &str, cb: &GroupCallbacks, lower: lower::Lower) -> Result<Finalized, String> {
    let g = qqlive_core::groups::evaluate_groups(event_line, cb)?;
    if lower.event_sha256 != g.event_sha256 {
        return Err(format!("lower: wrong event (record {} vs event {})", lower.event_sha256, g.event_sha256));
    }
    lower.require_full()?;
    let core_json: Value = serde_json::from_str(&g.json).map_err(|e| e.to_string())?;
    let cj = &core_json;
    let report = json!({"entry": "qqlive_core::groups::evaluate_groups", "schema": cj["schema"], "status": g.status.as_str(),
        "validation": cj["validation"], "core_trust": CORE_TRUST, "status_claims": cj["status_claims"], "groups": cj["groups"],
        "held": cj["held"], "roles": cj["roles"], "event_realization_checks": cj["event_realization_checks"], "n_ids": cj["n_ids"]});
    let mut f = assemble::combine(&g.event_sha256, event_line, &g.packets, &lower, report)?;
    core_withhold(&mut f, "groups", g.status.as_str());
    cross_check(&f, &g.values)?;
    require_complete(f)
}
