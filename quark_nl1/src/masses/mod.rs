//! The one place for the masses. All modules take them from here. The limits and nodes of the program were tested only with these values.
//! All integrals are in units of the top mass, so the programs need m_H/m_t and, for the unit GeV^-2, m_t itself.
use std::cell::Cell;
/// top mass in GeV as a fraction
pub const MT_GEV: (i64, i64) = (1733, 10);
/// Higgs mass in GeV as a fraction
pub const MH_GEV: (i64, i64) = (125, 1);
type Two = ((i64, i64), (i64, i64));
thread_local! { static TEST: Cell<Option<Two>> = const { Cell::new(None) }; }
fn now() -> Two { TEST.with(|t| t.get()).unwrap_or((MT_GEV, MH_GEV)) }
fn gcd(a: i64, b: i64) -> i64 { if b == 0 { a.abs() } else { gcd(b, a % b) } }
fn red(a: i64, b: i64) -> (i64, i64) { let g = gcd(a, b); (a / g, b / g) }
/// m_t in GeV
pub fn mt() -> (i64, i64) { let (t, _) = now(); red(t.0, t.1) }
/// m_t^2 in GeV^2
pub fn mt2() -> (i64, i64) { let t = mt(); (t.0 * t.0, t.1 * t.1) }
/// 1/m_t in 1/GeV
pub fn mt_inv() -> (i64, i64) { let t = mt(); (t.1, t.0) }
/// m_H/m_t
pub fn h() -> (i64, i64) { let (t, h) = now(); red(h.0 * t.1, h.1 * t.0) }
/// (m_H/m_t)^2
pub fn h2() -> (i64, i64) { let x = h(); (x.0 * x.0, x.1 * x.1) }
/// the text that names the masses in the record
pub fn tag() -> String { let (t, h) = now(); format!("masses mt={}/{} GeV mh={}/{} GeV", t.0, t.1, h.0, h.1) }
