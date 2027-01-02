//! One exact event for all programs: numbers of any length, the rule from momenta to the event, and the event line `NL1v1`.
//! The rule stands in EVENT_RULE.md.
use crate::fl::Fl;
use crate::kinematics::{mdot, SHELL_TOLERANCE};
use crate::num::{Real, Wide};

/// A number of the input. Doubles are what they are; texts are read into 768 bits (231 digits) without passing through a double.
#[derive(Clone, Debug)]
pub struct Number { pub value: Wide, pub text: Option<String>, /** half a unit of the last digit given */ pub half: f64 }
impl Number {
    pub fn double(x: f64) -> Self { Number { value: Fl::from_f64_any(x), text: None, half: 0.5 * f64::EPSILON * x.abs() } }
    pub fn exact(value: Wide) -> Self { Number { value, text: None, half: 0.0 } }
    /// `173.3`, `1.733e2` or `1733/10`. Fractions and numbers with fewer than 16 significant digits count as exact.
    pub fn parse(s: &str) -> Result<Self, String> {
        let t = s.trim();
        let bad = || format!("{:?} is not a decimal number or a fraction", t.chars().take(60).collect::<String>());
        let read = |s: &str| -> Result<(Wide, f64), String> {
            let (man, ex) = match s.find(['e', 'E']) { Some(i) => (&s[..i], s[i + 1..].parse::<i32>().map_err(|_| bad())?), None => (s, 0) };
            let plain = man.strip_prefix(['-', '+']).unwrap_or(man);
            if ex.abs() > 1000 || plain.matches('.').count() > 1 || !plain.bytes().any(|c| c.is_ascii_digit()) || !plain.bytes().all(|c| c.is_ascii_digit() || c == b'.') { return Err(bad()); }
            let significant = plain.trim_start_matches(['0', '.']).bytes().filter(|c| *c != b'.').count();
            let decimals = plain.find('.').map_or(0, |i| plain.len() - i - 1) as i32;
            Ok((Wide::parse(s), if significant < 16 { 0.0 } else { 0.5 * 10f64.powi(ex - decimals) }))
        };
        let (value, half) = match t.split_once('/') {
            Some((a, b)) => { let (a, b) = (read(a)?.0, read(b)?.0); if b.is_zero() { return Err(bad()); } (a / b, 0.0) }
            None => read(t)?,
        };
        if !(value.to_f64().abs() < 1e150) { return Err(bad()); }
        Ok(Number { value, text: Some(t.into()), half })
    }
    pub fn to<T: Real>(&self) -> T { T::from_wide(&self.value) }
    pub fn f64(&self) -> f64 { self.value.to_f64() }
}

/// `n` significant digits; a plain `0` for zero.
pub fn decimal(x: &Wide, n: usize) -> String { if x.is_zero() { "0".into() } else { x.sci(n.clamp(1, 228)) } }
/// The certified digits of a number with absolute error `e`: down to the error, and two more.
pub fn certified(x: &Wide, e: f64) -> String {
    let (f, k) = x.frexp();
    if f == 0.0 { return "0".into(); }
    let size = (f.abs().log2() + k as f64) * std::f64::consts::LOG10_2;
    decimal(x, if e > 0.0 { (size.floor() - e.log10().floor() + 3.0).max(1.0) as usize } else { 228 })
}

/// An event in 768 bits after the rule, in the unit of the input: beams, top, antitop, Higgs, all with positive energy.
#[derive(Clone, Debug)]
pub struct Point {
    pub momenta: [[Wide; 4]; 5], pub top: Wide, pub higgs: Wide,
    /// Largest change of a component by the rule, relative to the largest energy.
    pub misfit: f64,
    /// By how much each component of the input is uncertain.
    pub size: [[f64; 4]; 5],
}

type V = [Wide; 4];
fn add(a: &V, b: &V) -> V { std::array::from_fn(|m| a[m] + b[m]) }
fn sub(a: &V, b: &V) -> V { std::array::from_fn(|m| a[m] - b[m]) }
fn small(e: i32) -> f64 { 2f64.powi(e) }

impl Point {
    /// The rule. The working types repeat it on the result, where it changes nothing but the last bit.
    pub fn new(p: &[[Number; 4]; 5], top: &Number, higgs: &Number) -> Result<Self, String> {
        let (mt, mh) = (top.value, higgs.value);
        if !(mt.is_pos() && mh.is_pos()) { return Err("masses must be positive".into()); }
        let given: [V; 5] = std::array::from_fn(|i| std::array::from_fn(|m| p[i][m].value));
        let shell = |v: &V, m: Wide| -> V { let mut r = *v; r[0] = <Wide as Real>::sqrt(v[1] * v[1] + v[2] * v[2] + v[3] * v[3] + m * m); r };
        let (a, b, t, tb) = (shell(&given[0], Wide::ZERO), shell(&given[1], Wide::ZERO), shell(&given[2], mt), shell(&given[3], mt));
        let (q, k) = (add(&a, &b), add(&t, &tb));
        let (qq, qk, kk) = (mdot(&q, &q), mdot(&q, &k), mdot(&k, &k));
        let disc = qk * qk - qq * (kk - mh * mh);
        if !(qq.is_pos() && disc.is_pos()) { return Err("not a physical event: no positive energy for the Higgs boson".into()); }
        let f = (qk + <Wide as Real>::sqrt(disc)) / qq;
        let (a, b) = (a.map(|x| x * f), b.map(|x| x * f));
        let h = sub(&add(&a, &b), &k);
        let momenta = [a, b, t, tb, h];
        let scale = given.iter().map(|v| v[0].to_f64().abs()).fold(0.0, f64::max);
        let mut misfit = 0f64;
        for i in 0..5 { for m in 0..4 {
            let d = (momenta[i][m] - given[i][m]).to_f64().abs() / scale;
            if !(d <= SHELL_TOLERANCE) { return Err(format!("momentum {} misses its mass shell or conservation by {d:.1e} of the largest energy", i + 1)); }
            misfit = misfit.max(d);
        } }
        // Rounding of the digits given; if the misfit is larger than that explains, all components are uncertain by it.
        let half: [[f64; 4]; 5] = std::array::from_fn(|i| std::array::from_fn(|m| p[i][m].half));
        let largest = half.iter().flatten().fold(0.0f64, |a, b| a.max(*b)) / scale;
        let floor = if misfit > 32.0 * largest + small(-700) { misfit * scale } else { 0.0 };
        Ok(Point { momenta, top: mt, higgs: mh, misfit, size: half.map(|v| v.map(|x| x.max(floor))) })
    }

    /// `NL1v1 s t13 t14 t23 t24 sign`: exact reduced fractions in units of m_t^2; here with the denominator 10^`decimals`.
    pub fn line(&self, decimals: usize) -> Result<String, String> {
        let p = &self.momenta;
        let m2 = (self.top * self.top).recip();
        let two = Wide::from_i64(2);
        let dot = |i: usize, j: usize| two * mdot(&p[i], &p[j]) * m2;
        let one = Wide::one();
        let mut r = String::from("NL1v1");
        for x in [dot(0, 1), one - dot(0, 2), one - dot(0, 3), one - dot(1, 2), one - dot(1, 3)] { r += " "; r += &fraction(&x, decimals.clamp(1, 190)); }
        // Volume p1.(top x antitop) in the c.m. frame, from four-vectors: eps(p1, p2, top, antitop).
        let o = volume(&p[0], &p[1], &p[2], &p[3]);
        if o.is_zero() { return Err("all momenta lie in one plane, for example because the Higgs boson is at rest or along the beams: such a point is refused beyond the Born level; take one close by".into()); }
        Ok(r + if o.is_pos() { " 1" } else { " -1" })
    }

    /// The event of a line: c.m. frame, first beam along +z, top with px > 0 and py = 0. Momenta in the unit of the masses.
    pub fn from_line(line: &str, top: &Number, higgs: &Number) -> Result<Self, String> {
        let (mt, mh) = (top.value, higgs.value);
        if !(mt.is_pos() && mh.is_pos()) { return Err("masses must be positive".into()); }
        let f: Vec<&str> = line.trim_end_matches('\n').split(' ').collect();
        if f.len() != 7 || f[0] != "NL1v1" || !(f[6] == "1" || f[6] == "-1") { return Err("event line: NL1v1 s t13 t14 t23 t24 sign expected, separated by single spaces, sign 1 or -1".into()); }
        let v: Vec<Wide> = f[1..6].iter().map(|x| read_fraction(x)).collect::<Result<_, _>>()?;
        let (one, half) = (Wide::one(), Wide::one().shl(-1));
        let s = v[0];
        let h2 = { let h = mh / mt; h * h };
        if !s.is_pos() { return Err("event line: s must be positive".into()); }
        let w = <Wide as Real>::sqrt(s);
        // 2 p1.pj = 1 - t1j = sqrt(s) (Ej - zj), 2 p2.pj = sqrt(s) (Ej + zj)
        let leg = |t1: Wide, t2: Wide| { let (a, b) = ((one - t1) / w, (one - t2) / w); ((a + b) * half, (b - a) * half) };
        let ((e3, z3), (e4, z4)) = (leg(v[1], v[3]), leg(v[2], v[4]));
        // Transverse momenta; E^2 - z^2 = (1-t1j)(1-t2j)/s keeps its digits near the beam.
        let pt3 = (one - v[1]) * (one - v[3]) / s - one;
        let pt4 = (one - v[2]) * (one - v[4]) / s - one;
        let e5 = w - e3 - e4;
        // p3.p4 from the mass of the Higgs boson: h2 = s + 2 + 2 p3.p4 - 2 sqrt(s) (E3 + E4)
        let p34 = (h2 - s) * half - one + w * (e3 + e4);
        let cross = e3 * e4 - z3 * z4 - p34;
        if !(pt3.is_pos() && pt4.is_pos() && e3.is_pos() && e4.is_pos() && e5.is_pos()) { return Err("event line: no real momenta with positive energies".into()); }
        let x3 = <Wide as Real>::sqrt(pt3);
        let x4 = cross / x3;
        let y2 = pt4 - x4 * x4;
        if !y2.is_pos() { return Err(if y2.is_zero() { "all momenta lie in one plane, for example because the Higgs boson is at rest or along the beams: such a point is refused beyond the Born level; take one close by".into() } else { "event line: no real momenta (Gram determinant not negative)".into() }); }
        let y4 = <Wide as Real>::sqrt(y2);
        let y4 = if f[6] == "1" { y4 } else { -y4 };
        let (zero, beam) = (Wide::ZERO, w * half);
        let m: [V; 5] = [[beam, zero, zero, beam], [beam, zero, zero, -beam], [e3, x3, zero, z3], [e4, x4, y4, z4], [e5, -x3 - x4, -y4, -z3 - z4]];
        let p = m.map(|v| v.map(|x| Number::exact(x * mt)));
        let mut r = Point::new(&p, top, higgs)?;
        r.size = [[0.0; 4]; 5];
        Ok(r)
    }
}

/// eps(a, b, c, d) with the sign of a.(c x d) in the frame a + b = 0, times a positive factor.
fn volume(a: &V, b: &V, c: &V, d: &V) -> Wide {
    let q = add(a, b);
    // det of the rows q, a, c, d in the order (E, x, y, z)
    let det3 = |x: [Wide; 3], y: [Wide; 3], z: [Wide; 3]| x[0] * (y[1] * z[2] - y[2] * z[1]) - x[1] * (y[0] * z[2] - y[2] * z[0]) + x[2] * (y[0] * z[1] - y[1] * z[0]);
    let minor = |v: &V, k: usize| -> [Wide; 3] { let r: Vec<Wide> = (0..4).filter(|m| *m != k).map(|m| v[m]).collect(); [r[0], r[1], r[2]] };
    let (mut s, mut size) = (Wide::ZERO, 0f64);
    for k in 0..4 { let t = q[k] * det3(minor(a, k), minor(c, k), minor(d, k)); size = size.max(t.to_f64().abs()); if k % 2 == 0 { s += t } else { s -= t } }
    if s.to_f64().abs() < size * small(-500) { Wide::ZERO } else { s }
}

/// Non-negative integer, 32 bits per word, lowest first.
#[derive(Clone, PartialEq, Debug)]
struct Big(Vec<u32>);
impl Big {
    fn parse(s: &str) -> Big { let mut r = Big(vec![]); for c in s.bytes() { r.mul_add(10, (c - b'0') as u32); } r }
    fn mul_add(&mut self, m: u32, a: u32) { let mut c = a as u64; for x in self.0.iter_mut() { let v = *x as u64 * m as u64 + c; *x = v as u32; c = v >> 32; } if c > 0 { self.0.push(c as u32); } }
    /// Quotient and remainder.
    fn div(&self, d: u32) -> (Big, u32) { let mut q = self.0.clone(); let mut r = 0u64; for x in q.iter_mut().rev() { let v = r << 32 | *x as u64; *x = (v / d as u64) as u32; r = v % d as u64; } (Big(q).trim(), r as u32) }
    fn trim(mut self) -> Big { while self.0.last() == Some(&0) { self.0.pop(); } self }
    fn is_zero(&self) -> bool { self.0.is_empty() }
    fn less(&self, o: &Big) -> bool { if self.0.len() != o.0.len() { return self.0.len() < o.0.len(); } for (a, b) in self.0.iter().rev().zip(o.0.iter().rev()) { if a != b { return a < b; } } false }
    fn sub(&self, o: &Big) -> Big { let (mut r, mut b) = (self.0.clone(), 0i64); for (i, x) in r.iter_mut().enumerate() { let v = *x as i64 - *o.0.get(i).unwrap_or(&0) as i64 + b; *x = v as u32; b = v >> 32; } Big(r).trim() }
    /// Greatest common divisor is one. Halves and subtracts.
    fn coprime(mut a: Big, mut b: Big) -> bool {
        let one = Big(vec![1]);
        let even = |x: &Big| x.0.first().map_or(true, |v| v & 1 == 0);
        if even(&a) && even(&b) { return false; }
        loop {
            if a.is_zero() { return b == one; }
            if b.is_zero() { return a == one; }
            while even(&a) { a = a.div(2).0; }
            while even(&b) { b = b.div(2).0; }
            if a.less(&b) { std::mem::swap(&mut a, &mut b); }
            a = a.sub(&b);
        }
    }
    fn text(&self) -> String { let (mut v, mut parts) = (self.clone(), vec![]); while !v.is_zero() { let (q, r) = v.div(1_000_000_000); parts.push(r); v = q; } match parts.pop() { None => "0".into(), Some(t) => parts.iter().rev().fold(t.to_string(), |s, p| s + &format!("{p:09}")) } }
}

/// x rounded to `decimals` places as a reduced fraction.
fn fraction(x: &Wide, decimals: usize) -> String {
    let y = x.abs() * Wide::pow10(decimals as i64) + Wide::one().shl(-1);
    let (mut n, mut d) = (Big::parse(&y.integer_digits()).trim(), Big::parse(&format!("1{}", "0".repeat(decimals))));
    if n.is_zero() { return "0/1".into(); }
    for p in [2, 5] { loop { let ((a, r), (b, q)) = (n.div(p), d.div(p)); if r != 0 || q != 0 { break; } n = a; d = b; } }
    format!("{}{}/{}", if x.is_neg() { "-" } else { "" }, n.text(), d.text())
}
fn read_fraction(t: &str) -> Result<Wide, String> {
    let bad = |w: &str| format!("event line: {w}: {:?}", t.chars().take(60).collect::<String>());
    let (n, d) = t.split_once('/').ok_or_else(|| bad("a fraction n/d expected"))?;
    let m = n.strip_prefix('-').unwrap_or(n);
    let plain = |x: &str| !x.is_empty() && x.len() <= 200 && x.bytes().all(|c| c.is_ascii_digit()) && (x == "0" || !x.starts_with('0'));
    if !plain(m) || !plain(d) || d == "0" { return Err(bad("not a fraction of whole numbers with at most 200 digits")); }
    if m != "0" && !Big::coprime(Big::parse(m), Big::parse(d)) { return Err(bad("fraction not reduced")); }
    let v = Wide::parse(m) / Wide::parse(d);
    Ok(if n.starts_with('-') { -v } else { v })
}

#[cfg(test)]
mod tests {
    use super::*;
    const ED: &str = "NL1v1 36000000/3003289 -276357/50000 -158649/100000 -158287/100000 -100881/20000 1";
    #[test]
    fn line_and_back() {
        let (t, h) = (Number::parse("173.3").unwrap(), Number::parse("125").unwrap());
        for sign in ["1", "-1"] {
            let l = format!("{} {sign}", &ED[..ED.len() - 2]);
            let p = Point::from_line(&l, &t, &h).unwrap();
            assert!(p.misfit < 1e-200, "{}", p.misfit);
            // sqrt(s) = 600 GeV
            assert!((p.momenta[0][0].to_f64() - 300.0).abs() < 1e-12);
            let back = p.line(190).unwrap();
            let (a, b): (Vec<&str>, Vec<&str>) = (l.split(' ').collect(), back.split(' ').collect());
            assert_eq!(a[2..], b[2..], "short decimals come back exactly");
            assert!((read_fraction(a[1]).unwrap() - read_fraction(b[1]).unwrap()).to_f64().abs() < 1e-189);
        }
    }
    #[test]
    fn numbers() {
        for (a, b) in [("173.3", "1733/10"), ("1.733e2", "1733/10"), ("-0.25", "-1/4"), ("+3", "3")] { assert!((Number::parse(a).unwrap().value - Number::parse(b).unwrap().value).to_f64().abs() < 1e-220, "{a}"); }
        for bad in ["", "x", "1.2.3", "1/0", "--1", "1e", ".", "nan", "1/2/3", "0x3", "1e9999"] { assert!(Number::parse(bad).is_err(), "{bad}"); }
        assert_eq!(Number::parse("173.3").unwrap().half, 0.0);
        assert!((Number::parse("0.12345678901234567").unwrap().half / 5e-18 - 1.0).abs() < 1e-12);
        let x = Number::parse("0.1234567890123456789012345678901234567890").unwrap();
        assert_eq!(decimal(&x.value, 40), "1.234567890123456789012345678901234567890e-1");
        // Down to the digit of the error, and two more.
        assert_eq!(certified(&x.value, 3e-6), "1.2345679e-1");
        // A double and the decimal that it looks like are different numbers.
        assert!((Number::double(173.3).value - Number::parse("173.3").unwrap().value).to_f64().abs() > 1e-15);
    }
    #[test]
    fn bad_lines() {
        let (t, h) = (Number::parse("173.3").unwrap(), Number::parse("125").unwrap());
        for bad in [ED.replace("50000 ", "50000  "), ED.replace("36000000/3003289", "72000000/6006578"), ED.replace("36000000/3003289", "7/1"), ED.replace("-276357/50000", "3/2"), ED.replace("NL1v1", "NL1v2"), format!("{ED} 1"), ED.replace("-158649/100000", "-1.58649"), ED.replace("-276357/50000", "-9/1")] { assert!(Point::from_line(&bad, &t, &h).is_err(), "{bad}"); }
    }
}
