//! Strict pp-tth-nl1-v1 role packet parser and renderer.
//! Exactly the keys schema, event_sha256, role, ids, method, status, issues, coeffs (no extras, no duplicates,
//! ASCII only). ids must equal the contract roster of `role` exactly (stable-ID set AND hashes). coeffs are five
//! [Re, Im, errRe, errIm] tuples (eps^-4 .. eps^0) of strict decimal strings; errors may be null only with
//! status "diagnostic". Payload status is a CLAIM: nothing here asserts trusted provenance.
use crate::contract::*;
use crate::util::*;
use numerica::domains::rational::Rational;
use serde_json::{Value, json};
use std::collections::BTreeSet;

pub const MAX_PACKET_BYTES: usize = 1 << 20;
pub const KEYS: [&str; 8] = ["schema", "event_sha256", "role", "ids", "method", "status", "issues", "coeffs"];
pub const EPS_ORDERS: [i32; 5] = [-4, -3, -2, -1, 0];
pub const MAX_TEXT: usize = 4000;
pub const MAX_ISSUES: usize = 256;

#[derive(Clone, Debug, PartialEq)]
pub enum Status {
    Diagnostic,
    Validated,
}

#[derive(Clone, Debug)]
pub struct Num {
    pub text: String,
    pub value: Rational,
}

#[derive(Clone, Debug)]
pub struct RolePacket {
    pub sha256: String,
    pub event_sha256: String,
    pub role: String,
    pub ids: Vec<String>,
    pub method: String,
    pub status: Status,
    pub issues: Vec<String>,
    /// [eps][0=Re,1=Im,2=errRe,3=errIm]; values always Some, errors None if unavailable
    pub coeffs: Vec<[Option<Num>; 4]>,
    /// reasons this packet cannot count as validated (empty <=> payload claims validated with full errors)
    pub held: Vec<String>,
    /// non-holding notes (e.g. explicit zero uncertainty)
    pub notes: Vec<String>,
}

fn text_ok(s: &str, what: &str) -> Result<(), String> {
    if s.is_empty() || s.len() > MAX_TEXT || s.trim().is_empty() {
        return Err(format!("packet: {what} empty/blank or longer than {MAX_TEXT}"));
    }
    if s.bytes().any(|c| !(0x20..0x7f).contains(&c)) {
        return Err(format!("packet: {what} must be printable ASCII"));
    }
    Ok(())
}

fn is_hex64(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c))
}

/// parse and validate one role packet (no event binding; see `parse_for_event`)
pub fn parse_packet(text: &str) -> Result<RolePacket, String> {
    if text.len() > MAX_PACKET_BYTES {
        return Err("packet: too large".into());
    }
    let v = crate::strict::parse(text.as_bytes()).map_err(|e| format!("packet: {e}"))?;
    let o = v.as_object().ok_or("packet: top level must be an object")?;
    let got: BTreeSet<&str> = o.keys().map(|k| k.as_str()).collect();
    let want: BTreeSet<&str> = KEYS.iter().copied().collect();
    if got != want {
        let extra: Vec<_> = got.difference(&want).collect();
        let missing: Vec<_> = want.difference(&got).collect();
        return Err(format!("packet: key set mismatch (extra {extra:?}, missing {missing:?})"));
    }
    if v["schema"] != PACKET_SCHEMA {
        return Err(format!("packet: schema must be {PACKET_SCHEMA}"));
    }
    let event_sha256 = v["event_sha256"].as_str().ok_or("packet: event_sha256 must be a string")?;
    if !is_hex64(event_sha256) {
        return Err("packet: event_sha256 must be 64 lowercase hex".into());
    }
    let role = v["role"].as_str().ok_or("packet: role must be a string")?;
    let c = contract();
    let members = c.roster.get(role).ok_or_else(|| format!("packet: unknown role {role:?}"))?;
    let ids = v["ids"].as_object().ok_or("packet: ids must be an object")?;
    let got_ids: BTreeSet<&str> = ids.keys().map(|k| k.as_str()).collect();
    let want_ids: BTreeSet<&str> = members.keys().map(|k| k.as_str()).collect();
    if got_ids != want_ids {
        let extra: Vec<_> = got_ids.difference(&want_ids).collect();
        let missing: Vec<_> = want_ids.difference(&got_ids).collect();
        return Err(format!("packet: role {role} ID set mismatch (extra {extra:?}, missing {missing:?})"));
    }
    for (id, hv) in ids {
        if hv.as_str() != Some(members[id].as_str()) {
            return Err(format!("packet: stable hash mismatch for {id}"));
        }
    }
    let method = v["method"].as_str().ok_or("packet: method must be a string")?;
    text_ok(method, "method")?;
    let status = match v["status"].as_str() {
        Some("diagnostic") => Status::Diagnostic,
        Some("validated") => Status::Validated,
        _ => return Err("packet: status must be \"diagnostic\" or \"validated\"".into()),
    };
    let mut issues = Vec::new();
    let mut iset = BTreeSet::new();
    let ia = v["issues"].as_array().ok_or("packet: issues must be an array")?;
    if ia.len() > MAX_ISSUES {
        return Err("packet: too many issues".into());
    }
    for x in ia {
        let s = x.as_str().ok_or("packet: issues must be strings")?;
        text_ok(s, "issue")?;
        if !iset.insert(s) {
            return Err(format!("packet: duplicate issue {s:?}"));
        }
        issues.push(s.to_string());
    }
    let ca = v["coeffs"].as_array().ok_or("packet: coeffs must be an array")?;
    if ca.len() != 5 {
        return Err("packet: coeffs must have exactly 5 entries (eps^-4..eps^0)".into());
    }
    let mut held = Vec::new();
    let mut notes = Vec::new();
    let mut coeffs = Vec::new();
    let part = ["re", "im", "err_re", "err_im"];
    for (k, row) in ca.iter().enumerate() {
        let r = row.as_array().ok_or("packet: coeff entry must be an array")?;
        if r.len() != 4 {
            return Err("packet: coeff entry must be [Re,Im,errRe,errIm]".into());
        }
        let mut out: [Option<Num>; 4] = Default::default();
        for j in 0..4 {
            let tag = format!("eps{}:{}", EPS_ORDERS[k], part[j]);
            match &r[j] {
                Value::Null if j >= 2 => {
                    if status == Status::Validated {
                        return Err(format!("packet: null uncertainty {tag} requires status diagnostic"));
                    }
                    held.push(format!("uncertainty_unavailable:{tag}"));
                }
                Value::Null => return Err(format!("packet: {tag} is null (missing terms are never zero)")),
                Value::String(s) => {
                    let (q, _) = parse_decimal_strict(s).map_err(|e| format!("packet: {tag}: {e}"))?;
                    if j >= 2 && q.is_negative() {
                        return Err(format!("packet: {tag} negative uncertainty"));
                    }
                    if j >= 2 && s.starts_with('-') {
                        return Err(format!("packet: {tag} signed uncertainty"));
                    }
                    if j >= 2 && q.is_zero() {
                        notes.push(format!("explicit_zero_uncertainty:{tag}"));
                    }
                    out[j] = Some(Num { text: s.clone(), value: q });
                }
                _ => return Err(format!("packet: {tag} must be a decimal string{}", if j >= 2 { " or null" } else { "" })),
            }
        }
        coeffs.push(out);
    }
    if status == Status::Diagnostic {
        held.insert(0, "status_diagnostic".into());
    }
    if !issues.is_empty() {
        held.push(format!("issues_reported:{}", issues.len()));
    }
    if method.to_ascii_uppercase().contains("SYNTHETIC") {
        held.push("synthetic_marker_in_method".into());
    }
    let mut idv: Vec<String> = ids.keys().cloned().collect();
    idv.sort();
    Ok(RolePacket {
        sha256: sha_hex(text.as_bytes()),
        event_sha256: event_sha256.into(),
        role: role.into(),
        ids: idv,
        method: method.into(),
        status,
        issues,
        coeffs,
        held,
        notes,
    })
}

/// parse a packet and bind it to an event hash
pub fn parse_for_event(text: &str, event_sha256: &str) -> Result<RolePacket, String> {
    let p = parse_packet(text)?;
    if p.event_sha256 != event_sha256 {
        return Err(format!("packet: wrong event (packet {} vs event {})", p.event_sha256, event_sha256));
    }
    Ok(p)
}

/// render a contract-conforming role packet (for role crates); the result is re-parsed before return.
/// coeffs[k] = [Re, Im, errRe, errIm] decimal strings, errors None => null (status must be diagnostic).
pub fn render_packet(event_sha256: &str, role: &str, method: &str, status: Status, issues: &[String], coeffs: &[[Option<String>; 4]; 5]) -> Result<String, String> {
    let members = contract().roster.get(role).ok_or_else(|| format!("unknown role {role:?}"))?;
    let ids: serde_json::Map<String, Value> = members.iter().map(|(k, v)| (k.clone(), Value::String(v.clone()))).collect();
    let cs: Vec<Value> = coeffs.iter().map(|r| Value::Array(r.iter().map(|x| x.as_ref().map(|s| Value::String(s.clone())).unwrap_or(Value::Null)).collect())).collect();
    let v = json!({"schema": PACKET_SCHEMA, "event_sha256": event_sha256, "role": role, "ids": ids, "method": method,
        "status": if status == Status::Validated { "validated" } else { "diagnostic" }, "issues": issues, "coeffs": cs});
    let s = serde_json::to_string(&v).map_err(|e| e.to_string())?;
    parse_packet(&s)?;
    Ok(s)
}
