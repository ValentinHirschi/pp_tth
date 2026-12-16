//! Shared test fixtures. Group callbacks here are TEST FIXTURES: their decimals are derived from a hash of
//! (event hash, role) at run time. They are not physics, carry no stored values, and exist only to exercise
//! the combiner plumbing until real role producers are available.
#![allow(dead_code)]
use qqlive_core::groups::GroupCallbacks;
use qqlive_core::packet::{Status, render_packet};
use qqlive_core::util::sha_hex;

pub const FIXTURE_METHOD: &str = "test fixture: decimals derived from a hash of the event and role, not physics";

/// deterministic signed coefficients from sha256(event_sha:role)
pub fn fixture_coeffs(event_sha: &str, role: &str, null_err: bool) -> [[Option<String>; 4]; 5] {
    let h = sha_hex(format!("{event_sha}:{role}").as_bytes());
    let d: Vec<u32> = h.chars().map(|c| c.to_digit(16).unwrap()).collect();
    let mut c: [[Option<String>; 4]; 5] = Default::default();
    for k in 0..5 {
        let b = &d[k * 12..k * 12 + 12];
        let sgn = |x: u32| if x % 2 == 1 { "-" } else { "" };
        c[k][0] = Some(format!("{}{}.{}{}{}{}e{}", sgn(b[0]), b[1] % 9 + 1, b[2] % 10, b[3] % 10, b[4] % 10, b[5] % 10, k as i64 - 3));
        c[k][1] = Some(format!("{}{}.{}{}{}e{}", sgn(b[6]), b[7] % 9 + 1, b[8] % 10, b[9] % 10, b[10] % 10, k as i64 - 4));
        c[k][2] = if null_err && k == 4 { None } else { Some(format!("{}e-12", b[11] % 7 + 1)) };
        c[k][3] = Some(format!("{}e-13", b[11] % 5 + 1));
    }
    c
}

pub fn fixture_packet(event_line: &str, role: &str, status: Status, issues: &[String], null_err: bool, method: &str) -> String {
    let sha = sha_hex(event_line.as_bytes());
    render_packet(&sha, role, method, status, issues, &fixture_coeffs(&sha, role, null_err)).unwrap()
}

pub fn fixture_lines(event_line: &str, roles: &[&str]) -> Result<String, String> {
    let mut out = String::new();
    for r in roles {
        out += &fixture_packet(event_line, r, Status::Validated, &[], false, FIXTURE_METHOD);
        out.push('\n');
    }
    Ok(out)
}

pub fn fx_q36_mixed8(l: &str) -> Result<String, String> {
    fixture_lines(l, &["q36", "mixed8"])
}
pub fn fx_topline8_topside6(l: &str) -> Result<String, String> {
    fixture_lines(l, &["topline8", "topside6"])
}
pub fn fx_q11(l: &str) -> Result<String, String> {
    fixture_lines(l, &["q11"])
}
pub fn fx_triangle6(l: &str) -> Result<String, String> {
    fixture_lines(l, &["triangle6"])
}
pub fn fx_penta4(l: &str) -> Result<String, String> {
    fixture_lines(l, &["penta4"])
}
pub fn fx_crossline8(l: &str) -> Result<String, String> {
    fixture_lines(l, &["crossline8"])
}

pub fn fixture_callbacks() -> GroupCallbacks {
    GroupCallbacks {
        q36_mixed8: fx_q36_mixed8,
        topline8_topside6: fx_topline8_topside6,
        q11: fx_q11,
        triangle6: fx_triangle6,
        penta4: fx_penta4,
        crossline8: fx_crossline8,
    }
}
