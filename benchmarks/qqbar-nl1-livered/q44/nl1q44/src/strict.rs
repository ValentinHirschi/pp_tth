//! Strict output checks for pp-tth-nl1-v1 role packets and the two-line q36+mixed8 bundle.
//!
//! The rules follow the consumer side (qqlive-core group intake): decimal strings
//! `-?(0|[1-9][0-9]*)(\.[0-9]+)?([eE][+-]?[0-9]{1,3})?` with at most 80 mantissa digits and |exponent| <= 400
//! (so no NaN, Inf, hex, '+' or whitespace); exactly the eight keys in contract order with no duplicates;
//! printable ASCII text; ids equal to the contract roster of the role; nonnegative uncertainties; and for the bundle
//! exactly two LF-terminated lines, q36 then mixed8, no CR, no blank or extra line, at most 2 MiB.
//! Every packet produced by this crate passes these checks before it is returned.
use serde_json::Value;
use std::collections::BTreeMap;

pub const KEYS: [&str; 8] = ["schema", "event_sha256", "role", "ids", "method", "status", "issues", "coeffs"];
pub const ROLES: [&str; 2] = ["q36", "mixed8"];
pub const MAX_PACKET_BYTES: usize = 1 << 20;
pub const MAX_BUNDLE_BYTES: usize = 2 << 20;
pub const MAX_TEXT: usize = 4000;
pub const MAX_ISSUES: usize = 256;

/// strict decimal grammar (see module documentation)
pub fn check_decimal(s: &str) -> Result<(), String> {
    let b = s.as_bytes();
    let mut i = 0;
    if b.first() == Some(&b'-') {
        i += 1;
    }
    let i0 = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    let ip = &s[i0..i];
    if ip.is_empty() || (ip.len() > 1 && ip.starts_with('0')) {
        return Err(format!("bad decimal string {s:?}"));
    }
    let mut nfrac = 0;
    if i < b.len() && b[i] == b'.' {
        i += 1;
        let f0 = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        nfrac = i - f0;
        if nfrac == 0 {
            return Err(format!("bad decimal fraction {s:?}"));
        }
    }
    let mut exp: i64 = 0;
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        i += 1;
        let es = i;
        if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
            i += 1;
        }
        let e0 = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        if i == e0 || i - e0 > 3 {
            return Err(format!("bad decimal exponent {s:?}"));
        }
        exp = s[es..i].parse::<i64>().map_err(|_| format!("bad exponent {s:?}"))?;
    }
    if i != b.len() {
        return Err(format!("trailing bytes in decimal string {s:?}"));
    }
    if ip.len() + nfrac > 80 || exp.abs() > 400 {
        return Err(format!("decimal string out of bounds {s:?}"));
    }
    Ok(())
}

pub fn check_text(s: &str, what: &str) -> Result<(), String> {
    if s.is_empty() || s.len() > MAX_TEXT || s.trim().is_empty() {
        return Err(format!("{what}: empty/blank or longer than {MAX_TEXT}"));
    }
    if s.bytes().any(|c| !(0x20..0x7f).contains(&c)) {
        return Err(format!("{what}: must be printable ASCII"));
    }
    Ok(())
}

/// Keys of the top-level JSON object in textual order (duplicates kept), with the byte span of each raw value.
/// Does not trust a map type, so duplicate or reordered keys are visible.
pub fn top_level_entries(json: &str) -> Result<Vec<(String, std::ops::Range<usize>)>, String> {
    let b = json.as_bytes();
    if b.first() != Some(&b'{') || b.last() != Some(&b'}') {
        return Err("packet: not a single JSON object".into());
    }
    let mut out: Vec<(String, std::ops::Range<usize>)> = vec![];
    let mut depth = 0i32;
    let mut i = 0;
    let mut expect_key = false;
    let mut val_start: Option<usize> = None;
    while i < b.len() {
        match b[i] {
            b'"' => {
                let st = i + 1;
                i += 1;
                while i < b.len() && b[i] != b'"' {
                    if b[i] == b'\\' {
                        i += 1;
                    }
                    i += 1;
                }
                if i >= b.len() {
                    return Err("packet: unterminated string".into());
                }
                if depth == 1 && expect_key {
                    out.push((json[st..i].to_string(), 0..0));
                    expect_key = false;
                }
            }
            b':' if depth == 1 => val_start = Some(i + 1),
            b'{' | b'[' => {
                depth += 1;
                if depth == 1 {
                    expect_key = true;
                }
            }
            b'}' | b']' => {
                if depth == 1 {
                    if let (Some(vs), Some(last)) = (val_start.take(), out.last_mut()) {
                        last.1 = vs..i;
                    }
                }
                depth -= 1;
            }
            b',' if depth == 1 => {
                if let (Some(vs), Some(last)) = (val_start.take(), out.last_mut()) {
                    last.1 = vs..i;
                }
                expect_key = true;
            }
            _ => {}
        }
        i += 1;
    }
    if depth != 0 {
        return Err("packet: unbalanced JSON".into());
    }
    Ok(out)
}

/// keys of the top-level JSON object in textual order (duplicates kept)
pub fn top_level_keys(json: &str) -> Result<Vec<String>, String> {
    Ok(top_level_entries(json)?.into_iter().map(|(k, _)| k).collect())
}

/// the contract roster of a role (stable ID -> hash)
pub fn roster(role: &str) -> Option<BTreeMap<String, String>> {
    match role {
        "q36" => Some(crate::q36::phys::REG.iter().map(|r| (r.1.to_string(), r.2.to_string())).collect()),
        "mixed8" => Some(m8hpc::GROUP_IDS.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect()),
        _ => None,
    }
}

fn is_hex64(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c))
}

/// Strictly check one packet line of this crate: role `role`, optional expected event hash.
pub fn check_packet(line: &str, role: &str, event_sha256: Option<&str>) -> Result<(), String> {
    if line.len() > MAX_PACKET_BYTES {
        return Err("packet: too large".into());
    }
    if !line.is_ascii() || line.contains('\n') || line.contains('\r') {
        return Err("packet: must be one ASCII line".into());
    }
    let entries = top_level_entries(line)?;
    let keys: Vec<&str> = entries.iter().map(|(k, _)| k.as_str()).collect();
    if keys != KEYS {
        return Err(format!("packet: keys {keys:?} differ from contract order {KEYS:?} (missing, extra, duplicate or reordered)"));
    }
    let v: Value = serde_json::from_str(line).map_err(|e| format!("packet: JSON: {e}"))?;
    if v["schema"] != crate::live::SCHEMA {
        return Err("packet: schema".into());
    }
    let sha = v["event_sha256"].as_str().ok_or("packet: event_sha256 not a string")?;
    if !is_hex64(sha) {
        return Err("packet: event_sha256 must be 64 lowercase hex".into());
    }
    if let Some(e) = event_sha256 {
        if sha != e {
            return Err("packet: event_sha256 differs from the event".into());
        }
    }
    if v["role"] != role {
        return Err(format!("packet: role {} where {role} expected", v["role"]));
    }
    let want = roster(role).ok_or_else(|| format!("packet: unknown role {role}"))?;
    let ids = v["ids"].as_object().ok_or("packet: ids not an object")?;
    let got: BTreeMap<String, String> = ids.iter().map(|(k, x)| (k.clone(), x.as_str().unwrap_or("").to_string())).collect();
    let raw_ids = top_level_keys(&line[entries[3].1.clone()])?;
    if got != want || raw_ids.len() != want.len() {
        return Err("packet: ids differ from the contract roster".into());
    }
    let method = v["method"].as_str().ok_or("packet: method not a string")?;
    check_text(method, "packet: method")?;
    if method.to_ascii_uppercase().contains("SYNTHETIC") {
        return Err("packet: method carries a SYNTHETIC marker".into());
    }
    if v["status"] != "diagnostic" {
        return Err("packet: this crate only emits status diagnostic".into());
    }
    let iss = v["issues"].as_array().ok_or("packet: issues not an array")?;
    if iss.is_empty() || iss.len() > MAX_ISSUES {
        return Err("packet: issues must hold 1..=256 strings".into());
    }
    for (n, i) in iss.iter().enumerate() {
        let s = i.as_str().ok_or("packet: issue not a string")?;
        check_text(s, "packet: issue")?;
        if n == 0 && s != crate::live::PERMANENT_LIMITATION {
            return Err("packet: first issue must state the permanent diagnostic limitation".into());
        }
    }
    let cs = v["coeffs"].as_array().ok_or("packet: coeffs not an array")?;
    if cs.len() != 5 {
        return Err("packet: coeffs must hold five orders".into());
    }
    for (k, row) in cs.iter().enumerate() {
        let r = row.as_array().ok_or("packet: coeff row not an array")?;
        if r.len() != 4 {
            return Err("packet: coeff row must hold [Re, Im, errRe, errIm]".into());
        }
        for (j, x) in r.iter().enumerate() {
            match x {
                Value::Null if j >= 2 => {}
                Value::String(s) => {
                    check_decimal(s).map_err(|e| format!("packet: order {} field {j}: {e}", k as i32 - 4))?;
                    if j >= 2 && s.starts_with('-') {
                        return Err(format!("packet: order {} negative uncertainty", k as i32 - 4));
                    }
                }
                _ => return Err(format!("packet: order {} field {j} must be a decimal string{}", k as i32 - 4, if j >= 2 { " or null" } else { "" })),
            }
        }
    }
    Ok(())
}

/// Split and check the two-line bundle returned by [`crate::evaluate`] (q36 line, then mixed8 line, each with LF).
pub fn split_bundle(out: &str, event_sha256: Option<&str>) -> Result<[String; 2], String> {
    if out.is_empty() {
        return Err("bundle: empty".into());
    }
    if out.len() > MAX_BUNDLE_BYTES {
        return Err("bundle: larger than 2 MiB".into());
    }
    if !out.is_ascii() {
        return Err("bundle: non-ASCII".into());
    }
    if out.contains('\r') {
        return Err("bundle: CR".into());
    }
    let body = out.strip_suffix('\n').ok_or("bundle: must end with LF")?;
    let lines: Vec<&str> = body.split('\n').collect();
    if lines.len() != 2 {
        return Err(format!("bundle: expected exactly 2 lines, got {}", lines.len()));
    }
    for (n, l) in lines.iter().enumerate() {
        if l.trim().is_empty() {
            return Err(format!("bundle: blank line {}", n + 1));
        }
        if l.trim() != *l {
            return Err(format!("bundle: surrounding whitespace on line {}", n + 1));
        }
    }
    for (l, role) in lines.iter().zip(ROLES) {
        check_packet(l, role, event_sha256)?;
    }
    let s0: Value = serde_json::from_str(lines[0]).unwrap();
    let s1: Value = serde_json::from_str(lines[1]).unwrap();
    if s0["event_sha256"] != s1["event_sha256"] {
        return Err("bundle: the two packets name different events".into());
    }
    Ok([lines[0].to_string(), lines[1].to_string()])
}
