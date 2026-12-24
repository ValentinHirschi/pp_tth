//! Coefficients that are zero by counting. They are named with the reason; what the program computes in their place (the rest) is
//! judged: at most three errors and at most 1e-6 of the largest coefficient of the group, otherwise there is no finite number.
use crate::eval::{lowest, Eval};
use crate::assembly::{input::decimal, num::*};
/// where the computed rest stands. `None`: the program has no term at this order. `Line`: in a `rest` line, because the row holds a plain 0; without the
/// line the test is missing and there is no finite number. `Row`: in the row itself
#[derive(Clone, Copy, PartialEq)]
pub enum At { None, Line, Row }
/// part: 0 = re, 1 = im, 2 = both
pub struct Z { pub role: &'static str, pub k: i32, pub part: usize, pub at: At, pub why: &'static str }
const fn z(role: &'static str, k: i32, part: usize, at: At, why: &'static str) -> Z { Z { role, k, part, at, why } }
const ONE: &str = "one light bubble (at most 1/e) times a one-loop integral (at most 1/e^2)";
const REAL: &str = "the leading pole is a real number times real tree traces";
const SINGLE: &str = "light bubble (1/e) times a one-loop graph without a double pole (1/e)";
const TOP: &str = "light bubble (1/e) times the ultraviolet pole of the closed top loop (1/e)";
const TRI: &str = "light triangle in a one-loop graph: the leading pole is e^-2";
pub const LIST: [Z; 26] = [z("q36", -4, 2, At::Line, ONE), z("q36", -3, 1, At::Line, REAL), z("mixed8", -4, 2, At::None, TOP), z("mixed8", -3, 2, At::Line, TOP), z("mixed8", -2, 1, At::Line, REAL),
    z("q11", -4, 2, At::None, ONE), z("q11", -3, 2, At::Line, SINGLE), z("topline8", -4, 2, At::Line, ONE), z("topline8", -3, 2, At::Row, SINGLE), z("topside6", -4, 2, At::Line, ONE), z("topside6", -3, 2, At::Row, SINGLE),
    z("crossline8", -4, 2, At::Line, ONE), z("crossline8", -3, 1, At::Row, REAL), z("penta4", -4, 2, At::Line, ONE), z("penta4", -3, 1, At::Row, REAL),
    z("triangle6", -4, 2, At::None, TRI), z("triangle6", -3, 2, At::None, TRI), z("triangle6", -2, 1, At::Row, REAL), z("TRI6", -4, 2, At::None, TRI), z("TRI6", -3, 2, At::None, TRI), z("TRI6", -2, 1, At::Row, REAL),
    z("N", 0, 1, At::None, "the tree norm is real"), z("N'", 0, 1, At::None, "tree trace with real propagators"), z("G", -2, 1, At::Line, REAL), z("H", -2, 2, At::Line, "the closed top loop has no infrared pole and one simple ultraviolet pole"), z("H", -1, 1, At::Row, REAL)];
/// the largest |re| or |im| of a group over all orders
pub fn largest(e: &Eval, role: &str) -> Option<Q> { let mut m = zero(); for r in e.rows.get(role)? { for c in 0..2 { let x = decimal(&r[c]).ok()?.abs(); if x > m { m = x; } } } Some(m) }
/// (lines for the output, violations with the name of the group)
pub fn check(e: &Eval) -> (Vec<String>, Vec<(String, String)>) {
    let (mut o, mut bad) = (vec![], vec![]);
    for z in &LIST { let Some(rows) = e.rows.get(z.role) else { continue }; let Some(row) = rows.get((z.k - lowest(z.role)) as usize) else { continue }; let big = largest(e, z.role).unwrap_or_else(zero);
        for c in 0..2 { if z.part != 2 && z.part != c { continue; } let name = format!("zero {} e^{} {}", z.role, z.k, ["re", "im"][c]);
            if z.at == At::None { let clean = row[c] == "0" && row[c + 2] == "0"; o.push(format!("{name} rest not formed | {}", z.why)); if !clean { bad.push((z.role.to_string(), format!("{name}: a value stands where the program forms none"))); } continue; }
            let rest = e.rests.get(z.role).and_then(|r| r.get((z.k - lowest(z.role)) as usize)).filter(|r| r[c] != "-"); if rest.is_none() && z.at == At::Line && row[c] == "0" { let m = "the rest line is missing, the zero is not tested"; o.push(format!("{name} VIOLATED {m} | {}", z.why)); bad.push((z.role.to_string(), format!("{name}: {m}"))); continue; }
            let (v, er) = match rest { Some(r) => (r[c].clone(), r[c + 2].clone()), None => (row[c].clone(), row[c + 2].clone()) };
            let judged = (|| -> Result<String, String> { let (x, d) = (decimal(&v)?.abs(), decimal(&er)?); if d.is_negative() { return Err("negative error".into()); } if x > &d * &qi(3) { return Err(format!("rest {v} is more than three errors ({er})")); } if big.is_zero() && !x.is_zero() || x > &big * &q(1, 1_000_000) { return Err(format!("rest {v} is more than 1e-6 of the largest coefficient of the group")); }
                Ok(format!("rest/largest {:.1e} error/largest {:.1e}", if x.is_zero() { 0.0 } else { f(&(&x / &big)) }, if d.is_zero() { 0.0 } else { f(&(&d / &big)) })) })();
            match judged { Ok(t) => o.push(format!("{name} {t} | {}", z.why)), Err(m) => { o.push(format!("{name} VIOLATED {m} | {}", z.why)); bad.push((z.role.to_string(), format!("{name}: {m}"))); } } } }
    (o, bad)
}
