//! Exact rationals, decimal text, and a few constants as dyadic rationals with absolute error below 2^-(P-8).
use numerica::domains::{integer::Integer, rational::Rational};
use std::str::FromStr;
use std::sync::OnceLock;
pub type Q = Rational;
pub const P: u64 = 400;
pub fn q(a: i64, b: i64) -> Q { Rational::from((a, b)) }
pub fn qi(a: i64) -> Q { Rational::from(a) }
pub fn zero() -> Q { Rational::zero() }
fn two_p() -> &'static Q { static T: OnceLock<Q> = OnceLock::new(); T.get_or_init(|| Rational::from(Integer::from(2i64).pow(P))) }
/// round to a multiple of 2^-P
pub fn dy(x: &Q) -> Q { &Rational::from((x * two_p()).round_to_nearest_integer()) / two_p() }
pub fn pow10(e: u32) -> Q { Rational::from(Integer::from(10i64).pow(e as u64)) }

/// strict decimal: [-]digits[.digits][(e|E)[+-]digits]
pub fn dec(s: &str) -> Result<Q, String> {
    parse_decimal(s,false)
}
/// A mantissa of any length. Exponents have a separate allocation guard.
pub fn event_decimal(s:&str)->Result<Q,String>{parse_decimal(s,true)}
fn parse_decimal(s:&str,event:bool)->Result<Q,String>{
    let bad = || format!("not a decimal: {s:?}");
    let (neg, t) = match s.strip_prefix('-') { Some(r) => (true, r), None => (false, s) };
    let (m, e) = match t.find(['e', 'E']) { Some(i) => (&t[..i], &t[i + 1..]), None => (t, "0") };
    let (ip, fp) = match m.find('.') { Some(i) => (&m[..i], &m[i + 1..]), None => (m, "") };
    let ed = e.trim_start_matches(['+', '-']);
    if ip.is_empty() || ed.is_empty() || e.len() > ed.len() + 1 || m.ends_with('.')
        || !(ip.bytes().chain(fp.bytes()).chain(ed.bytes()).all(|c| c.is_ascii_digit())) { return Err(bad()); }
    let ex: i64 = e.parse().map_err(|_| bad())?;
    if ex.unsigned_abs() > 1_000_000 || !event && (ex.unsigned_abs()>2000 || s.len()>2000) { return Err(bad()); }
    let digits = format!("{ip}{fp}"); let digits = digits.trim_start_matches('0');
    let n = Integer::from_str(if digits.is_empty() { "0" } else { digits }).map_err(|_| bad())?;
    let k = ex - fp.len() as i64;
    if k.unsigned_abs()>u32::MAX as u64 {return Err(bad())}
    let mut v = Rational::from(n);
    if k >= 0 { v = &v * &pow10(k as u32) } else { v = &v / &pow10((-k) as u32) }
    Ok(if neg { v.neg() } else { v })
}
/// reduced fraction NUM/DEN of the event line
pub fn frac(s: &str) -> Result<Q, String> {
    let (a, b) = s.split_once('/').ok_or_else(|| format!("not NUM/DEN: {s}"))?;
    let ok = |t: &str| !t.is_empty() && t.bytes().all(|c| c.is_ascii_digit()) && (t == "0" || !t.starts_with('0'));
    if !ok(a.strip_prefix('-').unwrap_or(a)) || !ok(b) || b == "0" || a == "-0" { return Err(format!("not NUM/DEN: {s}")); }
    let (n, d) = (Integer::from_str(a).unwrap(), Integer::from_str(b).unwrap());
    if !n.gcd(&d).is_one() { return Err(format!("fraction not reduced: {s}")); }
    Ok(&Rational::from(n) / &Rational::from(d))
}
/// scientific text with n significant digits, rounded to nearest
pub fn sci(x: &Q, n: usize) -> String {
    if x.is_zero() { return "0".into(); }
    let a = x.abs();
    let mut e = (a.numerator().significant_bits() as f64 - a.denominator().significant_bits() as f64) * std::f64::consts::LOG10_2;
    e = e.floor(); let mut e = e as i64;
    let sh = |v: &Q, k: i64| if k >= 0 { v * &pow10(k as u32) } else { v / &pow10((-k) as u32) };
    loop {
        let m = sh(&a, -e);
        if m >= qi(10) { e += 1; continue; }
        if m < qi(1) { e -= 1; continue; }
        let r = sh(&a, n as i64 - 1 - e).round_to_nearest_integer().to_string();
        let (r, e) = if r.len() > n { (r[..n].to_string(), e + 1) } else { (r, e) };
        let f = if n > 1 { format!(".{}", &r[1..]) } else { String::new() };
        return format!("{}{}{}e{}", if x.is_negative() { "-" } else { "" }, &r[..1], f, e);
    }
}
pub fn f(x: &Q) -> f64 { sci(x, 17).parse().unwrap() }

fn atanh(x: &Q) -> Q { // |x| <= 1/3
    let x2 = dy(&(x * x)); let (mut t, mut s, mut k) = (dy(x), dy(x), 1i64);
    while !t.is_zero() { t = dy(&(&t * &x2)); k += 2; s = &s + &dy(&(&t / &qi(k))); }
    s
}
pub fn ln2() -> &'static Q { static T: OnceLock<Q> = OnceLock::new(); T.get_or_init(|| &atanh(&q(1, 3)) * &qi(2)) }
pub fn ln(x: &Q) -> Q {
    assert!(!x.is_zero() && !x.is_negative(), "ln of a non-positive number");
    let (mut m, mut k) = (x.clone(), 0i64);
    while m > q(3, 2) { m = &m / &qi(2); k += 1; }
    while m < q(3, 4) { m = &m * &qi(2); k -= 1; }
    dy(&(&(&atanh(&(&(&m - &qi(1)) / &(&m + &qi(1)))) * &qi(2)) + &(ln2() * &qi(k))))
}
pub fn sqrt(x: &Q) -> Q {
    let s = (&(x * two_p()) * two_p()).round_to_nearest_integer();
    let r = s.root(2); let r = &Rational::from(r) / two_p();
    let d = &(&r * &r) - x; assert!(&d.abs() * &pow10(100) < x + &qi(1), "square root failed"); r
}
pub fn acosh(c: &Q) -> Q { ln(&(c + &sqrt(&(&(c * c) - &qi(1))))) }
pub fn pi() -> &'static Q {
    static T: OnceLock<Q> = OnceLock::new();
    T.get_or_init(|| {
        let at = |n: i64| { let x2 = q(-1, n * n); let (mut t, mut s, mut k) = (dy(&q(1, n)), dy(&q(1, n)), 1i64);
            while !t.is_zero() { t = dy(&(&t * &x2)); k += 2; s = &s + &dy(&(&t / &qi(k))); } s };
        dy(&(&(&at(5) * &qi(16)) - &(&at(239) * &qi(4))))
    })
}
/// zeta(2), zeta(3), zeta(4)
pub fn zeta(n: usize) -> Q {
    static T: OnceLock<[Q; 3]> = OnceLock::new();
    let t = T.get_or_init(|| {
        let p2 = pi() * pi();
        let (mut s, mut b) = (zero(), qi(1)); // b = 1/C(2k,k)
        for k in 1..(P as i64 / 2 + 8) {
            b = dy(&(&(&b * &qi(k)) / &qi(2 * (2 * k - 1))));
            let t = &b / &qi(k * k * k); s = if k % 2 == 1 { &s + &t } else { &s - &t };
        }
        [dy(&(&p2 / &qi(6))), dy(&(&s * &q(5, 2))), dy(&(&(&p2 * &p2) / &qi(90)))]
    });
    t[n - 2].clone()
}
