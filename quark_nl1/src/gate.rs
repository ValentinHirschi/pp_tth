//! Exact checks of the event line before any work: form, physical region, distance from singular configurations.
use crate::assembly::{input, num::*};
/// dimensionless distances from the edges of the physical region and from degenerate configurations, all positive inside
pub fn distances(line: &str) -> Result<Vec<(&'static str, f64)>, String> {
    let k = input::kin(line)?; let t: Vec<&str> = line.split(' ').collect(); let v: Vec<Q> = t[1..6].iter().map(|x| frac(x)).collect::<Result<_, _>>()?;
    let h = Q::from(crate::masses::h2()); let s = f(&k.s); let sh = f(&sqrt(&h)); let s34 = &(&k.c34 + &qi(1)) * &qi(2); let one = qi(1);
    let s35 = &(&(&(&one + &k.s) - &qi(2)) + &v[2]) + &v[4]; let s45 = &(&(&(&one + &k.s) - &qi(2)) + &v[1]) + &v[3]; // (p3+p5)^2 = (q-p4)^2 = s+1-2 q.p4, 2 pi.p4 = 1-t_i4
    let edge = (1.0 + sh) * (1.0 + sh); let d = |x: &Q| x / &qi(2);
    let g = vec![vec![zero(), d(&k.s), d(&k.y[0]), d(&k.y[1])], vec![d(&k.s), zero(), d(&k.y[2]), d(&k.y[3])], vec![d(&k.y[0]), d(&k.y[2]), one.clone(), k.c34.clone()], vec![d(&k.y[1]), d(&k.y[3]), k.c34.clone(), one.clone()]];
    let mut o = vec![("sqrt(s) above production threshold", s.sqrt() / (2.0 + sh) - 1.0), ("velocity^2 of the top pair", f(&(&one - &(&qi(4) / &s34)))), ("(p3+p5)^2 above its edge", f(&s35) / edge - 1.0), ("(p4+p5)^2 above its edge", f(&s45) / edge - 1.0),
        ("Gram determinant / s^2", -f(&lap(&g)) / (s * s))];
    for (n, y) in ["2p1.p3/s", "2p1.p4/s", "2p2.p3/s", "2p2.p4/s"].iter().zip(&k.y) { o.push((n, f(y) / s)); }
    o.push(("m_t^2/s", 1.0 / s)); Ok(o)
}
fn lap(m: &[Vec<Q>]) -> Q { if m.len() == 1 { return m[0][0].clone(); } let mut s = zero(); for j in 0..m.len() { let sub: Vec<Vec<Q>> = m[1..].iter().map(|r| r.iter().enumerate().filter(|(i, _)| *i != j).map(|(_, x)| x.clone()).collect()).collect(); let t = &m[0][j] * &lap(&sub); s = if j % 2 == 0 { &s + &t } else { &s - &t }; } s }
/// Limits below which no number is given: just inside the smallest distances at which the normal setting was compared with longer calculations.
/// Closer to an edge nothing was compared. The quadrature of triangle6 has fixed nodes, and its error grows with a power of the distance.
/// m_t^2/s = 3e-6 is sqrt(s) = 100 TeV.
pub const LIMITS: [(&str, f64); 10] = [("sqrt(s) above production threshold", 2e-7), ("velocity^2 of the top pair", 9e-11), ("(p3+p5)^2 above its edge", 9e-10), ("(p4+p5)^2 above its edge", 9e-10), ("Gram determinant / s^2", 1.4e-14),
    ("2p1.p3/s", 4.5e-6), ("2p1.p4/s", 4.5e-6), ("2p2.p3/s", 4.5e-6), ("2p2.p4/s", 4.5e-6), ("m_t^2/s", 3e-6)];
/// Smallest distances at which triangle6 in f64 and in double-double was compared with longer calculations. LIMITS reach further down: outside this range
/// triangle6 is computed with 192 bits at once (two runs with other nodes and paths, no result when they differ by more than the tolerance).
/// Refused is only what LIMITS refuses.
pub const TRI_TESTED: [(&str, f64); 10] = [("sqrt(s) above production threshold", 1e-6), ("velocity^2 of the top pair", 2e-7), ("(p3+p5)^2 above its edge", 2e-7), ("(p4+p5)^2 above its edge", 2e-6), ("Gram determinant / s^2", 7e-15),
    ("2p1.p3/s", 1.3e-3), ("2p1.p4/s", 1.3e-3), ("2p2.p3/s", 1.3e-3), ("2p2.p4/s", 1.3e-3), ("m_t^2/s", 7.5e-5)];
/// Some(reason) outside the range of that test
pub fn tri_untested(line: &str) -> Result<Option<String>, String> { let d = distances(line)?; Ok(d.iter().find_map(|(n, x)| TRI_TESTED.iter().find(|l| l.0 == *n).filter(|l| *x < l.1).map(|_| format!("{n} is {x:.1e}")))) }
pub fn check(line: &str) -> Result<(), String> {
    if !line.is_ascii() || line.len() > 4000 { return Err("not an event line NL1v1".into()); } check_wide(line)?;
    crate::dressed::event::event(&format!("{line}\n")).map_err(|e|format!("{e}"))?;
    Ok(())
}
pub fn check_wide(line:&str)->Result<(),String>{
    let d = distances(line).map_err(|e| format!("{e}"))?; crate::dressed::event::event_wide(&format!("{line}\n")).map_err(|e| format!("{e}"))?;
    for (n, x) in &d { if !(*x > 0.0) { return Err(format!("{n} is {x:.1e}")); } if let Some(l) = LIMITS.iter().find(|l| l.0 == *n) { if *x < l.1 { return Err(format!("too close to a singular configuration: {n} is {x:.1e}, limit {:.1e}", l.1)); } } } Ok(())
}
