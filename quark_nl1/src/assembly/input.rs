//! The input of the assembly: values with errors of the eight groups and of the lower orders, and the kinematics.
use crate::assembly::consts::Kin;
use crate::assembly::lau::*;
use crate::assembly::num::*;
use std::collections::BTreeMap;
pub const ROLES: [&str; 8] = ["q36", "mixed8", "topline8", "topside6", "q11", "triangle6", "penta4", "crossline8"];
/// one input number: name, error (None: not usable, `note` says why), value
#[derive(Clone)]
pub struct Var { pub name: String, pub err: Option<Q>, pub note: String, /** the text is a plain 0 without decimals */ pub plain: bool }
#[derive(Clone)]
pub struct Supply { pub kin: std::rc::Rc<Kin>, pub vars: Vec<Var>, pub groups: BTreeMap<String, Lau>, pub n: C, pub np: C, pub g: Lau, pub h: Lau }
pub fn kin(line: &str) -> Result<Kin, String> {
    let t: Vec<&str> = line.split(' ').collect();
    if t.len() != 7 || t[0] != "NL1v1" || !(t[6] == "1" || t[6] == "-1") { return Err("event line".into()); }
    let v: Vec<Q> = t[1..6].iter().map(|x| frac(x)).collect::<Result<_, _>>()?; let one = qi(1);
    let h = Q::from(crate::masses::h2());
    let y: Vec<Q> = v[1..].iter().map(|x| &one - x).collect();
    let mut s34 = &(&h - &v[0]) + &qi(4); for x in &v[1..] { s34 = &s34 - x; }
    let c34 = &(&s34 / &qi(2)) - &one;
    let (rs, rh) = (sqrt(&v[0]), sqrt(&h)); let lim = &rs - &rh; // s > (2+sqrt h)^2 and sqrt(s34) < sqrt s - sqrt h
    if y.iter().any(|x| x <= &zero()) || c34 <= one || lim <= qi(2) || s34 >= &lim * &lim { return Err("event is not above threshold".into()); }
    // Gram determinant of p1,p2,p3,p4 must be negative
    let (z, m) = (zero(), one.clone()); let d = |x: &Q| x / &qi(2);
    let g = [[z.clone(), d(&v[0]), d(&y[0]), d(&y[1])], [d(&v[0]), z.clone(), d(&y[2]), d(&y[3])], [d(&y[0]), d(&y[2]), m.clone(), c34.clone()], [d(&y[1]), d(&y[3]), c34.clone(), m]];
    if det(&g.iter().map(|r| r.to_vec()).collect::<Vec<_>>()) >= zero() { return Err("event has no real momenta".into()); }
    Ok(Kin { s: v[0].clone(), y: [y[0].clone(), y[1].clone(), y[2].clone(), y[3].clone()], c34 })
}
fn det(m: &[Vec<Q>]) -> Q {
    if m.len() == 1 { return m[0][0].clone(); } let mut s = zero();
    for j in 0..m.len() { let sub: Vec<Vec<Q>> = m[1..].iter().map(|r| r.iter().enumerate().filter(|(i, _)| *i != j).map(|(_, x)| x.clone()).collect()).collect();
        let t = &m[0][j] * &det(&sub); s = if j % 2 == 0 { &s + &t } else { &s - &t }; } s
}
/// num::dec with a bound on the length of the exponent
pub fn decimal(s: &str) -> Result<Q, String> {
    if let Some((_, e)) = s.split_once(['e', 'E']) { if e.trim_start_matches(['+', '-']).len() > 4 { return Err(format!("exponent out of range: {s:?}")); } } dec(s)
}
