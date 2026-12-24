//! The strict form of an event line and its physical region, with exact arithmetic.
use crate::dressed::numer::*;
use numerica::domains::integer::Integer;
use numerica::domains::rational::Rational;

type R<T> = Result<T, String>;
fn reduced(t: &str) -> R<Rational> {
    let bad = || format!("event: bad rational token {:?}", t);
    let (n, d) = t.split_once('/').ok_or_else(bad)?;
    let nb = n.strip_prefix('-').unwrap_or(n);
    let plain = |x: &str| !x.is_empty() && x.bytes().all(|c| c.is_ascii_digit()) && (x == "0" || !x.starts_with('0'));
    if !plain(nb) || !plain(d) || d == "0" || (nb == "0" && (n != "0" || d != "1")) {
        return Err(bad());
    }
    let (a, b): (Integer, Integer) = (nb.parse().map_err(|_| bad())?, d.parse().map_err(|_| bad())?);
    if nb != "0" && a.gcd(&b) != Integer::from(1) {
        return Err(bad());
    }
    let r = &Rational::from(a) / &Rational::from(b);
    Ok(if n.starts_with('-') { r.neg() } else { r })
}
/// strict event line (with its LF) and exact physicality
pub fn event(line: &str) -> R<Kin> {
    if line.len()>4096 || line.split(' ').skip(1).take(5).flat_map(|s|s.split('/')).any(|s|s.trim_start_matches('-').len()>200) {
        return Err("event line: a fraction is too long".into())
    }
    event_wide(line)
}
pub fn event_wide(line:&str)->R<Kin>{
    let body = line.strip_suffix('\n').ok_or("event: line must end with a single LF")?;
    if body.bytes().any(|c| !(0x20..0x7f).contains(&c)) {
        return Err("event: exactly one line of printable ASCII required".into());
    }
    let t: Vec<&str> = body.split(' ').collect();
    if t.len() != 7 || t[0] != "NL1v1" {
        return Err("event: need NL1v1 and six values separated by single spaces".into());
    }
    let inv = [reduced(t[1])?, reduced(t[2])?, reduced(t[3])?, reduced(t[4])?, reduced(t[5])?];
    let o = match t[6] {
        "1" => 1,
        "-1" => -1,
        _ => return Err("event: orientation must be 1 or -1".into()),
    };
    let k = Kin::new("event", inv, o);
    let z = q(0);
    let x = &(&k.inv[0] - &q(4)) - &k.mh2;
    if !(x > z) || !(&x * &x > &q(16) * &k.mh2) {
        return Err("unphysical: below threshold".into());
    }
    let gm: Vec<Vec<Rational>> = k.g.iter().map(|r| r.to_vec()).collect();
    if !det(&gm).is_negative() {
        return Err("unphysical: Gram determinant not negative".into());
    }
    // axial frame: E_j = (g1j+g2j)/sqrt(s), z_j = (g2j-g1j)/sqrt(s), transverse momenta squared
    let s = &k.inv[0];
    let e = |j: usize| &k.g[0][j] + &k.g[1][j];
    let zz = |j: usize| &k.g[1][j] - &k.g[0][j];
    let pt = |i: usize, j: usize| &(&(&(&e(i) * &e(j)) - &(&zz(i) * &zz(j))) / s) - &k.g[i][j];
    let (q3, q4, n) = (pt(2, 2), pt(3, 3), pt(2, 3));
    if !(q3 > z) || !(&(&q3 * &q4) - &(&n * &n) > z) || !(e(2) > z) || !(e(3) > z) || !(&(&(s * &q(1)) - &e(2)) - &e(3) > z) {
        return Err("unphysical: no real momenta with positive energies".into());
    }
    Ok(k)
}
