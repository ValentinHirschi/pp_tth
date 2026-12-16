//! Synchronous in-process combiner over the six group callbacks.
//!
//! Each callback has the plain type `fn(&str) -> Result<String, String>`: it receives the complete NL1v1 event
//! line (with its LF) and must return exactly one compact pp-tth-nl1-v1 role packet per role of its group, one
//! JSON object per line, each line terminated by LF, in this fixed order:
//!
//! | slot                | lines (in order)        |
//! |---------------------|-------------------------|
//! | `q36_mixed8`        | `q36`, `mixed8`         |
//! | `topline8_topside6` | `topline8`, `topside6`  |
//! | `q11`               | `q11`                   |
//! | `triangle6`         | `triangle6`             |
//! | `penta4`            | `penta4`                |
//! | `crossline8`        | `crossline8`            |
//!
//! Enforced: valid physical event (exact realization passes before any callback runs); no two slots holding
//! the same function pointer (a best-effort guard against wiring mistakes, see below); callbacks called once
//! each in slot order; output ASCII, bounded, exact line count, final LF, no CR, no blank or extra lines
//! (missing group = empty output); every line parses strictly (no trailing data, no duplicate keys, bounded
//! decimal exponents); role at each position as above; stable IDs and hashes equal the roster; packet event hash
//! equals the event; no duplicate packet bytes or IDs; packets whose method text carries the self-declared
//! SYNTHETIC label are refused. Values are summed exactly with their signs (exact rationals of the decimal
//! strings).
//!
//! Not enforced, by design: callbacks are untrusted code and their output is unauthenticated. Function-pointer
//! comparison is not an identity check: Rust does not guarantee that distinct functions have distinct
//! addresses (identical bodies may be merged, giving a false refusal) and a trivial wrapper gives a new
//! address. The SYNTHETIC refusal only catches data that labels itself; unlabelled data cannot be recognized.
//! The packet `event_sha256` is computed by the producer from the line it received and proves nothing else.
//!
//! Packet `status` fields are payload claims. They are reported, never adopted: the result status is
//! `complete_unauthenticated` (no packet claims diagnostic, all uncertainties present, no issues) or
//! `complete_diagnostic`. This entry never reports a validated result.
use crate::contract::CONTRACT_SHA256;
use crate::event::parse_line;
use crate::packet::{RolePacket, Status, parse_for_event};
use crate::util::*;
use numerica::domains::rational::Rational;
use serde_json::{Value, json};

/// group callback: NL1v1 event line in, LF-terminated packet lines out
pub type GroupFn = fn(&str) -> Result<String, String>;

pub const SCHEMA: &str = "qqlive-core-groups-v1";
/// maximum bytes accepted from one callback
pub const MAX_GROUP_OUTPUT: usize = 2 << 20;

/// slot names and the roles each slot must return, in order
pub const GROUPS: [(&str, &[&str]); 6] = [
    ("q36_mixed8", &["q36", "mixed8"]),
    ("topline8_topside6", &["topline8", "topside6"]),
    ("q11", &["q11"]),
    ("triangle6", &["triangle6"]),
    ("penta4", &["penta4"]),
    ("crossline8", &["crossline8"]),
];

/// the six group callbacks; every field is required (a missing group does not compile)
#[derive(Clone, Copy)]
pub struct GroupCallbacks {
    pub q36_mixed8: GroupFn,
    pub topline8_topside6: GroupFn,
    pub q11: GroupFn,
    pub triangle6: GroupFn,
    pub penta4: GroupFn,
    pub crossline8: GroupFn,
}

impl GroupCallbacks {
    fn slots(&self) -> [GroupFn; 6] {
        [self.q36_mixed8, self.topline8_topside6, self.q11, self.triangle6, self.penta4, self.crossline8]
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GroupStatus {
    /// complete; no diagnostic claim, no unavailable uncertainty, no issues; claims NOT authenticated
    CompleteUnauthenticated,
    /// complete, but at least one packet is diagnostic, reports issues or lacks an uncertainty
    CompleteDiagnostic,
}

impl GroupStatus {
    pub fn as_str(&self) -> &'static str {
        match self {
            GroupStatus::CompleteUnauthenticated => "complete_unauthenticated",
            GroupStatus::CompleteDiagnostic => "complete_diagnostic",
        }
    }
}

/// typed result of `evaluate_groups`
#[derive(Debug)]
pub struct GroupSum {
    pub event_sha256: String,
    pub status: GroupStatus,
    /// exact signed sums [eps^-4..eps^0][0 = Re, 1 = Im]
    pub values: [[Rational; 2]; 5],
    /// exact linear sums of the uncertainties; None where any input uncertainty is unavailable
    pub errors: [[Option<Rational>; 2]; 5],
    /// the eight parsed role packets in slot order (q36, mixed8, topline8, topside6, q11, triangle6, penta4, crossline8)
    pub packets: Vec<RolePacket>,
    /// compact JSON report (schema qqlive-core-groups-v1)
    pub json: String,
}

/// split one callback output into exactly `n` LF-terminated lines
fn split_lines(slot: &str, out: &str, n: usize) -> Result<Vec<String>, String> {
    if out.is_empty() {
        return Err(format!("group {slot}: missing output (empty)"));
    }
    if out.len() > MAX_GROUP_OUTPUT {
        return Err(format!("group {slot}: output larger than {MAX_GROUP_OUTPUT} bytes"));
    }
    if !out.is_ascii() {
        return Err(format!("group {slot}: non-ASCII output"));
    }
    if out.contains('\r') {
        return Err(format!("group {slot}: CR in output"));
    }
    let body = out.strip_suffix('\n').ok_or_else(|| format!("group {slot}: output must end with LF"))?;
    let lines: Vec<&str> = body.split('\n').collect();
    if lines.len() != n {
        return Err(format!("group {slot}: expected exactly {n} line(s), got {} (missing or trailing/extra data)", lines.len()));
    }
    if let Some(i) = lines.iter().position(|l| l.trim().is_empty()) {
        return Err(format!("group {slot}: blank line {}", i + 1));
    }
    if let Some(i) = lines.iter().position(|l| l.trim() != *l) {
        return Err(format!("group {slot}: leading or trailing whitespace on line {}", i + 1));
    }
    Ok(lines.into_iter().map(String::from).collect())
}

/// Run the six callbacks on `event_line` and sum their packets exactly. See the module documentation.
pub fn evaluate_groups(event_line: &str, cb: &GroupCallbacks) -> Result<GroupSum, String> {
    let ev = parse_line(event_line)?;
    let real = crate::realize::realize(&ev)?;
    let fns = cb.slots();
    for i in 0..6 {
        for j in i + 1..6 {
            if std::ptr::fn_addr_eq(fns[i], fns[j]) {
                return Err(format!(
                    "callbacks: slots {} and {} hold the same function pointer (best-effort duplicate-slot check; not a provenance check)",
                    GROUPS[i].0, GROUPS[j].0
                ));
            }
        }
    }
    let mut texts: Vec<String> = Vec::with_capacity(8);
    let mut group_info = serde_json::Map::new();
    for (k, f) in fns.iter().enumerate() {
        let (slot, roles) = GROUPS[k];
        let out = f(&ev.line).map_err(|e| format!("group {slot}: callback failed: {e}"))?;
        let lines = split_lines(slot, &out, roles.len())?;
        let mut shas = Vec::new();
        for (pos, (line, want)) in lines.iter().zip(roles.iter()).enumerate() {
            let p = parse_for_event(line, &ev.sha256).map_err(|e| format!("group {slot} line {}: {e}", pos + 1))?;
            if p.role != *want {
                return Err(format!("group {slot} line {}: role/order mismatch: expected {want}, got {}", pos + 1, p.role));
            }
            if p.held.iter().any(|h| h == "synthetic_marker_in_method") {
                return Err(format!("group {slot} line {}: SYNTHETIC-marked packet refused (self-declared label)", pos + 1));
            }
            shas.push(p.sha256.clone());
            texts.push(line.clone());
        }
        group_info.insert(slot.into(), json!({"roles": roles, "output_sha256": sha_hex(out.as_bytes()), "packet_sha256": shas}));
    }
    let refs: Vec<&str> = texts.iter().map(|s| s.as_str()).collect();
    let s = crate::sum::sum_checked(&ev, &real, &refs)?;
    let mut packets = Vec::with_capacity(8);
    for t in &texts {
        packets.push(parse_for_event(t, &ev.sha256)?);
    }
    let diagnostic = packets.iter().any(|p| !p.held.is_empty() || p.status != Status::Validated) || s.errors.iter().flatten().any(|e| e.is_none());
    let status = if diagnostic { GroupStatus::CompleteDiagnostic } else { GroupStatus::CompleteUnauthenticated };
    let claims: serde_json::Map<String, Value> = packets
        .iter()
        .map(|p| (p.role.clone(), Value::String(if p.status == Status::Validated { "validated".into() } else { "diagnostic".into() })))
        .collect();
    let j = &s.json;
    let report = json!({
        "schema": SCHEMA,
        "event_sha256": ev.sha256,
        "event_line": ev.line.trim_end_matches('\n'),
        "contract_sha256": CONTRACT_SHA256,
        "status": status.as_str(),
        "validation": "none: packet status fields are payload claims, reported under status_claims and never adopted",
        "status_claims": claims,
        "groups": group_info,
        "held": j["held"],
        "roles": j["roles"],
        "n_ids": j["n_ids"],
        "summation": "exact signed rational sum of the decimal strings; errors linear sum + rendering residual, rendered upward",
        "coeffs_eps_m4_to_0": j["coeffs_eps_m4_to_0"],
        "exact_eps_m4_to_0": j["exact_eps_m4_to_0"],
        "event_realization_checks": j["event_realization_checks"],
    });
    let json = serde_json::to_string(&report).map_err(|e| e.to_string())?;
    Ok(GroupSum { event_sha256: ev.sha256.clone(), status, values: s.values, errors: s.errors, packets, json })
}
