//! Strict intake of `qqlive-lower/1` records (lower package `benchmarks/qqbar-nl1-livered/lower`), with two entry
//! paths:
//!
//! * production: a FRESH BOUND CALLBACK. The finalizer parses and realizes the event, calls the lower producer
//!   exactly once with that exact NL1v1 line, and binds the returned record to the SHA-256 of that line
//!   (`finalize_fresh`, `finalize_groups_fresh`). Output labelled `lower_source = fresh_callback`.
//! * offline: an EXPLICITLY UNTRUSTED OFFLINE RECORD (`finalize_untrusted_offline`, `check_untrusted_offline`), e.g.
//!   a file written earlier by the producer CLI. Output labelled `lower_source = untrusted_offline_packet`, status
//!   `untrusted_offline_diagnostic`; never a production result and never relabelled as a fresh callback.
//!
//! This module depends on no producer code and calls no external program. It checks the frame only: exact key sets,
//! schema, role, status (`diagnostic` only), the one bound producer method text, the bound conventions (chart exp,
//! mu = mt, HV scheme, units, flavour, projection, no-null tuples), masses mt = 1733/10 and mH = 125, the event hash,
//! no JSON null anywhere, and the provenance block (package, the four committed data-file hashes, projection master
//! order hash equal to the bound bank ordered key list hash, elementary package/schema/binding, heavy route in a
//! closed list, elementary coverage (columns, orders) and the columns 0..10 key binding hash of the bound bank,
//! transport digits consistent with the uncertainties). Then the shared record checks (`lower.rs`: decimals,
//! unsigned errors, relations, Becher-Neubert identities) and strict full population. The free-text `issues` are
//! required to be distinct non-blank strings but are never parsed: the producer documents them as wording that may
//! change; they are reported verbatim (finalized JSON and intake report) and never upgraded. Provenance fields are
//! CLAIMS of the producer: they are checked for consistency with the bound constants, they are not re-derived, and
//! nothing is validated.
//!
//! Frame (checked before any JSON parsing, `one_line_frame`): one compact JSON line exactly as the producer writes it,
//! optionally terminated by one LF; no CR anywhere, no other LF (pretty or multi-line JSON is refused; a newline inside
//! a string must be escaped as `\n`), no space or tab outside strings, every escape introducer inside a string starts
//! a JSON escape. Then `lower::strict_utf8_json` validates the ORIGINAL UTF-8 text (escapes, surrogate pairs, raw
//! controls, non-ASCII outside strings, full JSON syntax) BEFORE the ASCII conversion used by the core strict parser
//! (duplicate keys, depth, number tokens, trailing data) and requires the conversion to be lossless. Then the exact
//! top-level key set is checked before any member is looked at, so a missing member (for example `uncertainties`) is
//! an `Err`, never a panic.
use crate::assemble::Finalized;
use crate::frozen::*;
use crate::lower::{Lower, TOP_KEYS, parse_lower_record, strict_utf8_json};
use qqlive_core::groups::GroupCallbacks;
use serde_json::{Map, Value, json};

pub const LOWER_SOURCE_FRESH: &str = "fresh_callback";
pub const LOWER_SOURCE_OFFLINE: &str = "untrusted_offline_packet";
pub const STATUS_OFFLINE: &str = "untrusted_offline_diagnostic";

/// Path of the first JSON null (a qqlive-lower/1 record contains none).
fn first_null(v: &Value, at: &str) -> Option<String> {
    match v {
        Value::Null => Some(if at.is_empty() { "/".into() } else { at.to_string() }),
        Value::Array(a) => a.iter().enumerate().find_map(|(i, x)| first_null(x, &format!("{at}/{i}"))),
        Value::Object(m) => m.iter().find_map(|(k, x)| first_null(x, &format!("{at}/{k}"))),
        _ => None,
    }
}

/// Byte frame of one JSON record line. Inside strings every escape introducer must start a JSON escape (one of
/// `" \ / b f n r t u`; any other byte, including the first byte of a non-ASCII character, is refused here before any
/// parsing). `compact` additionally refuses spaces and tabs outside strings (the lower producer writes compact JSON).
/// Returns the body without its optional terminating LF.
pub fn one_line_frame<'a>(text_in: &'a str, what: &str, compact: bool) -> Result<&'a str, String> {
    if text_in.contains('\r') {
        return Err(format!("{what}: frame: CR not allowed (one LF-terminated JSON line)"));
    }
    let body = text_in.strip_suffix('\n').unwrap_or(text_in);
    if body.contains('\n') {
        return Err(format!("{what}: frame: LF inside the record (pretty or multi-line JSON refused; one JSON line, newlines inside strings escaped as \\n)"));
    }
    if body.trim_matches(|c: char| c.is_ascii_whitespace()) != body {
        return Err(format!("{what}: frame: leading or trailing whitespace (one JSON line and at most one terminating LF)"));
    }
    let (mut ins, mut esc) = (false, false);
    for (i, b) in body.bytes().enumerate() {
        if ins {
            if esc {
                if !matches!(b, b'"' | b'\\' | b'/' | b'b' | b'f' | b'n' | b'r' | b't' | b'u') {
                    return Err(format!("{what}: frame: invalid escape at byte {} (an escape introducer must start a JSON escape; a literal backslash is an escaped pair)", i - 1));
                }
                esc = false;
            } else if b == b'\\' {
                esc = true;
            } else if b == b'"' {
                ins = false;
            }
        } else if b == b'"' {
            ins = true;
        } else if compact && (b == b' ' || b == b'\t') {
            return Err(format!("{what}: frame: whitespace outside JSON strings at byte {i} (compact one-line JSON as written by the producer)"));
        }
    }
    Ok(body)
}

/// checked member lookup (never panics on a missing key)
fn member<'a>(o: &'a Map<String, Value>, k: &str, what: &str) -> Result<&'a Value, String> {
    o.get(k).ok_or_else(|| format!("qqlive-lower: {what}: missing member {k:?}"))
}

fn keys_exact(o: &Map<String, Value>, what: &str, want: &[&str]) -> Result<(), String> {
    let mut got: Vec<&str> = o.keys().map(String::as_str).collect();
    got.sort();
    let mut w = want.to_vec();
    w.sort();
    if got != w {
        return Err(format!("qqlive-lower: {what}: key set mismatch (got {got:?}, want {w:?})"));
    }
    Ok(())
}

fn hex64(v: &Value, what: &str) -> Result<String, String> {
    let s = v.as_str().ok_or_else(|| format!("qqlive-lower: {what} must be a string"))?;
    if s.len() != 64 || !s.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b)) {
        return Err(format!("qqlive-lower: {what} must be 64 lowercase hex digits"));
    }
    Ok(s.to_string())
}

fn small_int(v: &Value, what: &str, lo: i64, hi: i64) -> Result<i64, String> {
    v.as_i64()
        .filter(|d| (lo..=hi).contains(d) && v.to_string() == d.to_string())
        .ok_or_else(|| format!("qqlive-lower: {what} must be an integer {lo}..{hi}"))
}

/// Provenance block checks (returns a compact report).
fn check_provenance(top: &Map<String, Value>) -> Result<Value, String> {
    let p = member(top, "provenance", "record")?.as_object().ok_or("qqlive-lower: provenance must be an object")?;
    keys_exact(p, "provenance", &["data_sha256", "elementary", "heavy_route", "package", "projection_master_order_sha256", "transport_verified_digits"])?;
    if member(p, "package", "provenance")?.as_str() != Some(QQLIVE_LOWER_PACKAGE) {
        return Err(format!("qqlive-lower: provenance.package must be {QQLIVE_LOWER_PACKAGE:?}"));
    }
    let d = member(p, "data_sha256", "provenance")?.as_object().ok_or("qqlive-lower: provenance.data_sha256 must be an object")?;
    let want_paths: Vec<&str> = QQLIVE_LOWER_DATA_SHA256.iter().map(|(k, _)| *k).collect();
    keys_exact(d, "provenance.data_sha256", &want_paths)?;
    for (path, h) in QQLIVE_LOWER_DATA_SHA256 {
        if member(d, path, "provenance.data_sha256")?.as_str() != Some(h) {
            return Err(format!("qqlive-lower: provenance.data_sha256[{path}] differs from the committed file hash"));
        }
    }
    let proj = hex64(member(p, "projection_master_order_sha256", "provenance")?, "provenance.projection_master_order_sha256")?;
    if proj != QQLIVE_LOWER_BANK_ORDERED_KEYS_SHA256 {
        return Err("qqlive-lower: provenance.projection_master_order_sha256 is not the bound bank ordered key list hash".into());
    }
    let e = member(p, "elementary", "provenance")?.as_object().ok_or("qqlive-lower: provenance.elementary must be an object")?;
    let full = ["bank_ordered_keys_sha256", "columns", "columns_0_10_key_binding_sha256", "orders", "package", "schema", "supply_object_sha256"];
    keys_exact(e, "provenance.elementary", &full)?;
    let ep = "provenance.elementary";
    if member(e, "package", ep)?.as_str() != Some(QQLIVE_LOWER_ELEMENTARY_PACKAGE) || member(e, "schema", ep)?.as_str() != Some(QQLIVE_LOWER_ELEMENTARY_SCHEMA) {
        return Err("qqlive-lower: provenance.elementary package/schema differ from the bound elementary subcrate".into());
    }
    if member(e, "bank_ordered_keys_sha256", ep)?.as_str() != Some(QQLIVE_LOWER_BANK_ORDERED_KEYS_SHA256) {
        return Err("qqlive-lower: provenance.elementary.bank_ordered_keys_sha256 is not the bound bank ordered key list hash".into());
    }
    let bind = hex64(member(e, "columns_0_10_key_binding_sha256", ep)?, "provenance.elementary.columns_0_10_key_binding_sha256")?;
    if bind != QQLIVE_LOWER_COLUMNS_KEY_BINDING_SHA256 {
        return Err("qqlive-lower: provenance.elementary.columns_0_10_key_binding_sha256 is not the bound column key binding".into());
    }
    let obj = hex64(member(e, "supply_object_sha256", ep)?, "provenance.elementary.supply_object_sha256")?;
    let ints = |v: &Value, what: &str, lo: i64, hi: i64| -> Result<Vec<i64>, String> {
        v.as_array().ok_or_else(|| format!("qqlive-lower: {what} must be an array"))?.iter().map(|c| small_int(c, what, lo, hi)).collect()
    };
    let cols = ints(member(e, "columns", ep)?, "provenance.elementary.columns[]", 0, 10)?;
    if cols != QQLIVE_LOWER_ELEMENTARY_COLUMNS {
        return Err(format!("qqlive-lower: provenance.elementary.columns {cols:?} differ from the elementary coverage of the bound bank {QQLIVE_LOWER_ELEMENTARY_COLUMNS:?}"));
    }
    let ord = ints(member(e, "orders", ep)?, "provenance.elementary.orders[]", -4, 4)?;
    if ord != QQLIVE_LOWER_ELEMENTARY_ORDERS {
        return Err(format!("qqlive-lower: provenance.elementary.orders {ord:?} differ from the bound order range {QQLIVE_LOWER_ELEMENTARY_ORDERS:?}"));
    }
    let supply = json!({"columns": cols, "orders": ord, "key_binding_sha256": bind, "supply_object_sha256": obj});
    let route = member(p, "heavy_route", "provenance")?.as_str().ok_or("qqlive-lower: provenance.heavy_route must be a string")?;
    if !QQLIVE_LOWER_HEAVY_ROUTES.contains(&route) {
        return Err("qqlive-lower: provenance.heavy_route is not one of the bound heavy closed-top routes".into());
    }
    let digits = small_int(member(p, "transport_verified_digits", "provenance")?, "provenance.transport_verified_digits", 0, 40)?;
    let un = member(top, "uncertainties", "record")?.as_object().ok_or("qqlive-lower: uncertainties must be an object")?;
    let ud = member(un, "transport_verified_digits", "uncertainties")?;
    if ud.as_i64() != Some(digits) {
        return Err("qqlive-lower: provenance.transport_verified_digits differs from uncertainties.transport_verified_digits".into());
    }
    Ok(json!({"package": QQLIVE_LOWER_PACKAGE, "data_files": 4, "projection_master_order_sha256": proj, "heavy_route": route,
        "transport_verified_digits": digits, "elementary_supply": supply, "trust": "claims checked for consistency with bound constants; not re-derived; not validated"}))
}

/// Strict qqlive-lower/1 intake bound to an event hash (frame + provenance + shared checks + strict full population).
pub fn parse_qqlive_lower(text_in: &str, event_sha256: &str) -> Result<(Lower, Value), String> {
    if text_in.len() > crate::lower::MAX_LOWER_BYTES {
        return Err("qqlive-lower: record larger than 1 MiB".into());
    }
    let body = one_line_frame(text_in, "qqlive-lower", true)?;
    let v = strict_utf8_json(body, "qqlive-lower")?;
    if let Some(p) = first_null(&v, "") {
        return Err(format!("qqlive-lower: null at {p} (the producer refuses instead of emitting null; no zero filling)"));
    }
    let top = v.as_object().ok_or("qqlive-lower: record must be an object")?;
    // exact top-level key set BEFORE any member is looked at (a missing member is an Err, never a panic)
    keys_exact(top, "record", &TOP_KEYS)?;
    if top.get("schema").and_then(Value::as_str) != Some(QQLIVE_LOWER_SCHEMA) {
        return Err(format!("qqlive-lower: schema must be {QQLIVE_LOWER_SCHEMA:?}"));
    }
    let prov = check_provenance(top)?;
    let l = parse_lower_record(text_in, event_sha256)?;
    l.require_full()?;
    Ok((l, prov))
}

fn label(f: &mut Finalized, source: &str, prov: Value, calls: Option<u32>) {
    f.json["inputs"]["lower_source"] = json!(source);
    f.json["inputs"]["lower_frame"] = json!(QQLIVE_LOWER_SCHEMA);
    f.json["inputs"]["lower_provenance_check"] = prov;
    if let Some(c) = calls {
        f.json["inputs"]["lower_callback_calls"] = json!(c);
    }
    if source == LOWER_SOURCE_OFFLINE {
        f.status = STATUS_OFFLINE;
        f.json["status"] = json!(STATUS_OFFLINE);
        f.json["inputs"]["lower_trust"] = json!("EXPLICITLY UNTRUSTED offline record: not produced in this process for this call; diagnostic use only, never a production result");
    } else {
        f.json["inputs"]["lower_trust"] = json!("fresh: produced by the bound callback for exactly this event line in this call; record content checked, not validated");
    }
}

fn call_fresh(event_line: &str, lower: &dyn Fn(&str) -> Result<String, String>) -> Result<(String, String), String> {
    let ev = qqlive_core::event::parse_line(event_line)?;
    qqlive_core::realize::realize(&ev)?;
    let text = lower(event_line).map_err(|e| format!("lower producer (fresh callback) failed: {e}"))?;
    if text.trim().is_empty() {
        return Err("lower producer (fresh callback): missing output (empty)".into());
    }
    Ok((ev.sha256, text))
}

/// Production path: packets (exactly the eight roles) + a fresh bound lower callback (called once with `event_line`).
pub fn finalize_fresh(event_line: &str, packets: &[&str], lower: &dyn Fn(&str) -> Result<String, String>) -> Result<Finalized, String> {
    let (sha, text) = call_fresh(event_line, lower)?;
    let (l, prov) = parse_qqlive_lower(&text, &sha)?;
    let mut f = crate::finalize_parsed(event_line, packets, l)?;
    label(&mut f, LOWER_SOURCE_FRESH, prov, Some(1));
    Ok(f)
}

/// Production path with the six in-process group producers (qqlive-core GroupCallbacks) + a fresh bound lower callback.
pub fn finalize_groups_fresh(event_line: &str, cb: &GroupCallbacks, lower: &dyn Fn(&str) -> Result<String, String>) -> Result<Finalized, String> {
    let (sha, text) = call_fresh(event_line, lower)?;
    let (l, prov) = parse_qqlive_lower(&text, &sha)?;
    let mut f = crate::finalize_groups_parsed(event_line, cb, l)?;
    label(&mut f, LOWER_SOURCE_FRESH, prov, Some(1));
    Ok(f)
}

/// Offline path: an explicitly untrusted offline qqlive-lower/1 record. Same strict checks; result labelled
/// `untrusted_offline_diagnostic`.
pub fn finalize_untrusted_offline(event_line: &str, packets: &[&str], lower_record: &str) -> Result<Finalized, String> {
    let ev = qqlive_core::event::parse_line(event_line)?;
    qqlive_core::realize::realize(&ev)?;
    let (l, prov) = parse_qqlive_lower(lower_record, &ev.sha256)?;
    let mut f = crate::finalize_parsed(event_line, packets, l)?;
    label(&mut f, LOWER_SOURCE_OFFLINE, prov, None);
    Ok(f)
}

/// Intake report for an explicitly untrusted offline qqlive-lower/1 packet.
pub fn check_untrusted_offline(event_line: &str, lower_record: &str) -> Result<String, String> {
    let ev = qqlive_core::event::parse_line(event_line)?;
    qqlive_core::realize::realize(&ev)?;
    let (l, prov) = parse_qqlive_lower(lower_record, &ev.sha256)?;
    let v = json!({"schema": "qqlive-finalize-lower-check-v1", "event_sha256": ev.sha256, "lower_sha256": l.sha256, "lower_frame": QQLIVE_LOWER_SCHEMA,
        "lower_source": LOWER_SOURCE_OFFLINE, "status_claim": l.status_claim, "method_variant": l.method_variant, "null_cells": 0, "fully_populated": l.fully_populated(),
        "consistency_checks": l.checks, "provenance_check": prov, "validation": "none",
        "lower_issues": l.issues, "lower_issues_note": "producer free text, reported verbatim; not parsed, not interpreted, never upgraded"});
    serde_json::to_string(&v).map_err(|e| e.to_string())
}
