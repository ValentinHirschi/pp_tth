//! Analytic-only rigorous Laurent enclosures (orders -4..+3) for four two-loop masters with one unit mass:
//!   tadpole_sq        T^2                                  (product of two massive tadpoles)
//!   tadpole_x_bubble  T * B,  B = massless/massive bubble  (one-mass bubble times tadpole)
//!   sunrise_111       S(1,1,1)  two massless lines, one massive line, unit powers
//!   sunrise_211       S(2,1,1)  as above with the first massless line squared (dotted)
//! at the exact external invariant s < 0 (and an above-cut control point u > 2; the control evaluates 2F1 at
//! w = -1/(u-1), which needs |w| < 1).
//!
//! Arithmetic: Symbolica/Numerica RealBall (directed rounding) on exact rational inputs; constants and series
//! tails enter as explicit rational bounds. Serialization is signed-outward with true floor/ceil, and every emitted
//! interval is registered and re-verified after the written bytes are read back (see `readback_audit`).
use serde_json::{json, Value};
use std::cell::RefCell;
use std::collections::BTreeMap;
use std::str::FromStr;
use symbolica::domains::float::{Float, Real, RealBall, RealLike, RoundingDirection};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

pub const L: usize = 6; // jet degrees 0..5 (valuation -2 => orders -2..+3)
pub const LABELS: [&str; 4] = ["tadpole_sq", "tadpole_x_bubble", "sunrise_111", "sunrise_211"];
pub const SIG: i64 = 48; // significant decimal digits of serialized endpoints
pub const SCHEMA: &str = "sr15-analytic-four-v2";

// ------------------------------------------------------------------ exact helpers
pub fn ri(i: i64) -> Rational { Rational::from(i) }
pub fn rq(n: i64, d: i64) -> Rational { Rational::new(Integer::from(n), Integer::from(d)) }
pub fn p10(e: i64) -> Rational {
    if e >= 0 { Rational::from(Integer::from(10).pow(e as u64)) } else { Rational::new(Integer::from(1), Integer::from(10).pow((-e) as u64)) }
}
/// exact value of a decimal literal ("-1.25e-3", "7", "-0.5"); None if malformed
pub fn try_dec(s: &str) -> Option<Rational> {
    let s = s.trim();
    if s.is_empty() { return None; }
    let (mant, exp) = match s.find(|c| c == 'e' || c == 'E') {
        Some(i) => (&s[..i], s[i + 1..].parse::<i64>().ok()?),
        None => (s, 0),
    };
    if exp.abs() > 100_000 { return None; }
    let neg = mant.starts_with('-');
    let m = mant.strip_prefix('-').or_else(|| mant.strip_prefix('+')).unwrap_or(mant);
    let (ip, fp) = match m.find('.') { Some(i) => (&m[..i], &m[i + 1..]), None => (m, "") };
    if ip.is_empty() && fp.is_empty() { return None; }
    if !ip.chars().all(|c| c.is_ascii_digit()) || !fp.chars().all(|c| c.is_ascii_digit()) { return None; }
    let num = Integer::from_str(&format!("{ip}{fp}")).ok()?;
    let r = &Rational::from(num) * &p10(exp - fp.len() as i64);
    Some(if neg { -r } else { r })
}
pub fn dec(s: &str) -> Rational { try_dec(s).unwrap_or_else(|| panic!("malformed decimal")) }
/// exact rational "p/q" or decimal; None if malformed
pub fn try_rat(s: &str) -> Option<Rational> {
    let s = s.trim();
    match s.split_once('/') {
        Some((n, d)) => {
            let (n, d) = (Integer::from_str(n.trim()).ok()?, Integer::from_str(d.trim()).ok()?);
            if d.is_zero() { return None; }
            Some(Rational::new(n, d))
        }
        None => try_dec(s),
    }
}
pub fn qstr(q: &Rational) -> String { format!("{}/{}", q.numerator_ref(), q.denominator_ref()) }
fn qpow(x: &Rational, k: u32) -> Rational { let mut r = ri(1); for _ in 0..k { r = &r * x; } r }
fn qmax(a: Rational, b: Rational) -> Rational { if a >= b { a } else { b } }
fn f64q(x: &Rational) -> f64 { x.to_multi_prec_float(80).to_f64() } // reduction choices only, always re-checked exactly

/// true floor: largest integer n with n <= x. Numerica's Rational::floor truncates toward zero, so it is
/// corrected by an exact comparison and the invariant n <= x < n+1 is asserted.
pub fn floor_q(x: &Rational) -> Integer {
    let t = x.floor();
    let n = if &Rational::from(t.clone()) > x { t - Integer::from(1) } else { t };
    let nq = Rational::from(n.clone());
    assert!(&nq <= x && x < &(&nq + &ri(1)), "floor_q invariant");
    n
}
/// true ceiling: smallest integer n with n >= x
pub fn ceil_q(x: &Rational) -> Integer { -floor_q(&(-x.clone())) }
/// exact decimal exponent e with 10^e <= |x| < 10^(e+1), x != 0 (f64 only as a starting guess)
fn exp10(x: &Rational) -> i64 {
    let a = x.abs();
    let g = f64q(&a).log10().floor();
    let mut e = if g.is_finite() { g as i64 } else { 0 };
    while p10(e) > a { e -= 1; }
    while p10(e + 1) <= a { e += 1; }
    e
}
/// signed outward decimal: up=false gives the largest sig-digit decimal <= x, up=true the smallest >= x
pub fn dec_dir(x: &Rational, up: bool, sig: i64) -> String {
    if x.is_zero() { return "0".into(); }
    let sh = sig - 1 - exp10(x);
    let n = if up { ceil_q(&(x * &p10(sh))) } else { floor_q(&(x * &p10(sh))) };
    format!("{}e{}", n, -sh)
}
/// nearest decimal (ties upward), used only for a reported center whose rounding is accounted for
pub fn dec_near(x: &Rational, sig: i64) -> String {
    if x.is_zero() { return "0".into(); }
    let sh = sig - 1 - exp10(x);
    let n = floor_q(&(&(x * &p10(sh)) + &rq(1, 2)));
    format!("{}e{}", n, -sh)
}
/// earlier truncating rule (Numerica floor/ceil applied to the signed value) - kept ONLY as a falsifier target
pub fn dec_legacy(x: &Rational, up: bool, sig: i64) -> String {
    if x.is_zero() { return "0".into(); }
    let sh = sig - 1 - exp10(x);
    let sc = x * &p10(sh);
    let n = if up { sc.ceil() } else { sc.floor() };
    format!("{}e{}", n, -sh)
}

// ------------------------------------------------------------------ emission registry
pub struct Entry { pub id: String, pub lo: Rational, pub hi: Rational, pub exact: bool }
thread_local! { static REG: RefCell<Vec<Entry>> = RefCell::new(vec![]); }
pub fn reg_take() -> Vec<Entry> { REG.with(|r| std::mem::take(&mut *r.borrow_mut())) }
fn reg_push(lo: &Rational, hi: &Rational, exact: bool) -> String {
    REG.with(|r| {
        let mut r = r.borrow_mut();
        let id = format!("v{:05}", r.len());
        r.push(Entry { id: id.clone(), lo: lo.clone(), hi: hi.clone(), exact });
        id
    })
}
fn dist0(lo: &Rational, hi: &Rational) -> Option<Rational> {
    if lo > &ri(0) { Some(lo.clone()) } else if hi < &ri(0) { Some(-hi.clone()) } else { None }
}
/// emit a closed interval [lo, hi] (internal exact rationals): outward lo/hi, reported center with rounding, outward radius
pub fn emit_iv(lo: &Rational, hi: &Rational) -> Value {
    assert!(lo <= hi, "emit_iv: unordered internal interval");
    let id = reg_push(lo, hi, false);
    let mid = &(lo + hi) / &ri(2);
    let cs = dec_near(&mid, SIG + 2);
    let c = dec(&cs);
    let rad = qmax(&c - lo, hi - &c);
    json!({"lo": dec_dir(lo, false, SIG), "hi": dec_dir(hi, true, SIG), "center": cs,
           "center_rounding_abs_ub": dec_dir(&(&c - &mid).abs(), true, 3), "radius_out": dec_dir(&rad, true, 3), "ser_id": id})
}
pub fn emit_exact(q: &Rational) -> Value { let id = reg_push(q, q, true); json!({"exact": qstr(q), "ser_id": id}) }

// ------------------------------------------------------------------ balls
fn bq(x: &Rational, p: u32) -> RealBall { RealBall::from_rational_ball(x, &Rational::zero(), p) }
fn bi(i: i64, p: u32) -> RealBall { bq(&ri(i), p) }
fn widen(b: &RealBall, r: &Rational, p: u32) -> RealBall {
    let rr = Float::from_rational_round(r, p, RoundingDirection::Up);
    RealBall { center: b.center.clone(), radius: b.radius.add_round(&rr, p, RoundingDirection::Up) }
}
fn blo(b: &RealBall) -> Rational { b.lower_bound().to_rational() }
fn bhi(b: &RealBall) -> Rational { b.upper_bound().to_rational() }
fn babs_ub(b: &RealBall) -> Rational { qmax(blo(b).abs(), bhi(b).abs()) }
fn brad(b: &RealBall) -> Rational { b.radius.to_rational() }
fn bdisjoint(a: &RealBall, b: &RealBall) -> bool { bhi(a) < blo(b) || bhi(b) < blo(a) }
fn bcontains_q(a: &RealBall, x: &Rational) -> bool { blo(a) <= *x && *x <= bhi(a) }
fn bexact_zero(a: &RealBall) -> bool { blo(a).is_zero() && bhi(a).is_zero() }
/// half-width of [lo,hi] as an exact rational (upper bound of the distance of any point to the midpoint)
fn bhw(b: &RealBall) -> Rational { &(&bhi(b) - &blo(b)) / &ri(2) }
pub fn emit_ball(b: &RealBall) -> Value {
    let (lo, hi) = (blo(b), bhi(b));
    let mut v = emit_iv(&lo, &hi);
    let hw = bhw(b);
    v["half_width_ub"] = json!(dec_dir(&hw, true, 3));
    v["rel_half_width_ub"] = match dist0(&lo, &hi) { Some(d) => json!(dec_dir(&(&hw / &d), true, 3)), None => Value::Null };
    v["contains_zero"] = json!(dist0(&lo, &hi).is_none());
    v
}

#[derive(Clone)]
struct C { re: RealBall, im: RealBall }
impl C {
    fn r(re: RealBall, p: u32) -> C { C { re, im: bi(0, p) } }
    fn q(x: &Rational, p: u32) -> C { C::r(bq(x, p), p) }
    fn add(&self, o: &C) -> C { C { re: &self.re + &o.re, im: &self.im + &o.im } }
    fn sub(&self, o: &C) -> C { C { re: &self.re - &o.re, im: &self.im - &o.im } }
    fn neg(&self) -> C { C { re: -self.re.clone(), im: -self.im.clone() } }
    fn mul(&self, o: &C) -> C {
        C { re: &(&self.re * &o.re) - &(&self.im * &o.im), im: &(&self.re * &o.im) + &(&self.im * &o.re) }
    }
    fn scale(&self, b: &RealBall) -> C { C { re: &self.re * b, im: &self.im * b } }
    fn inv(&self) -> C {
        let n = &(&self.re * &self.re) + &(&self.im * &self.im);
        C { re: &self.re / &n, im: &(-self.im.clone()) / &n }
    }
}
fn emit_c(c: &C) -> Value { json!({"re": emit_ball(&c.re), "im": emit_ball(&c.im), "im_exact_zero_in_arithmetic": bexact_zero(&c.im)}) }

// ------------------------------------------------------------------ jets (truncated power series in e, degree < L)
type J = Vec<C>;
fn jzero(p: u32) -> J { (0..L).map(|_| C::q(&ri(0), p)).collect() }
fn jconst(c: C, p: u32) -> J { let mut j = jzero(p); j[0] = c; j }
fn jlin(c0: &Rational, c1: &Rational, p: u32) -> J { let mut j = jzero(p); j[0] = C::q(c0, p); j[1] = C::q(c1, p); j }
fn jadd(a: &J, b: &J) -> J { a.iter().zip(b).map(|(x, y)| x.add(y)).collect() }
fn jsub(a: &J, b: &J) -> J { a.iter().zip(b).map(|(x, y)| x.sub(y)).collect() }
fn jscale(a: &J, c: &C) -> J { a.iter().map(|x| x.mul(c)).collect() }
fn jmul(a: &J, b: &J, p: u32) -> J {
    let mut r = jzero(p);
    for i in 0..L { for k in 0..(L - i) { r[i + k] = r[i + k].add(&a[i].mul(&b[k])); } }
    r
}
fn jinv(a: &J, p: u32) -> J {
    let g0 = a[0].inv();
    let mut g = jzero(p);
    g[0] = g0.clone();
    for n in 1..L {
        let mut s = C::q(&ri(0), p);
        for k in 1..=n { s = s.add(&a[k].mul(&g[n - k])); }
        g[n] = s.mul(&g0).neg();
    }
    g
}
/// exp of a jet whose constant term is exactly zero (checked)
fn jexp0(f: &J, p: u32) -> J {
    assert!(bexact_zero(&f[0].re) && bexact_zero(&f[0].im), "jexp0 needs f0 == 0");
    let mut g = jzero(p);
    g[0] = C::q(&ri(1), p);
    for n in 1..L {
        let mut s = C::q(&ri(0), p);
        for k in 1..=n { s = s.add(&f[k].scale(&bi(k as i64, p)).mul(&g[n - k])); }
        g[n] = s.scale(&bq(&rq(1, n as i64), p));
    }
    g
}
/// exp(e * w) for a complex constant w
fn jexp_lin(w: &C, p: u32) -> J { let mut f = jzero(p); f[1] = w.clone(); jexp0(&f, p) }

#[derive(Clone)]
struct Lr { v: i32, j: J }
fn lmul(a: &Lr, b: &Lr, p: u32) -> Lr { Lr { v: a.v + b.v, j: jmul(&a.j, &b.j, p) } }
fn ldiv(a: &Lr, b: &Lr, p: u32) -> Lr { Lr { v: a.v - b.v, j: jmul(&a.j, &jinv(&b.j, p), p) } }
fn lj(j: J) -> Lr { Lr { v: 0, j } }
/// Laurent coefficient of e^o
fn lcoef(a: &Lr, o: i32, p: u32) -> C {
    let i = o - a.v;
    if i < 0 { C::q(&ri(0), p) } else { assert!((i as usize) < L, "order outside jet"); a.j[i as usize].clone() }
}

// ------------------------------------------------------------------ constants with rigorous bounds
struct K { gamma: RealBall, pi: RealBall, ln2: RealBall, z: [RealBall; 6], diag: Value, ok: bool }

fn atanh_inv_series(y: &Rational, p: u32, tol_bits: u32) -> RealBall {
    // 2*atanh(y) = 2 sum y^(2j+1)/(2j+1), |y|<=1/2 ; tail <= 2 ybar^(2J+1)/((2J+1)(1-ybar^2)), ybar >= |y| rational
    let ya = y.abs();
    assert!(ya <= rq(1, 2));
    let yb = bq(y, p);
    let y2 = &yb * &yb;
    let mut pw = yb.clone();
    let mut s = bi(0, p);
    let tol = Rational::new(Integer::from(1), Integer::from(2).pow(tol_bits as u64));
    let ybar = Rational::new(ceil_q(&(&ya * &Rational::from(Integer::from(2).pow(40)))), Integer::from(2).pow(40));
    assert!(ybar >= ya && ybar < ri(1));
    let mut ybar_pw = ybar.clone();
    let mut j = 0usize;
    loop {
        let tail = &(&ri(2) * &ybar_pw) / &(&ri((2 * j + 1) as i64) * &(&ri(1) - &(&ybar * &ybar)));
        if tail <= tol { return widen(&(&s * &bi(2, p)), &tail, p); }
        s = &s + &(&pw / &bi((2 * j + 1) as i64, p));
        pw = &pw * &y2;
        ybar_pw = &(&ybar_pw * &ybar) * &ybar;
        j += 1;
    }
}
/// ln(q) for rational q>0 with rigorous enclosure (f64 only chooses k; |y|<=1/2 is asserted exactly)
fn ln_q(q: &Rational, ln2: &RealBall, p: u32) -> RealBall {
    assert!(!q.is_negative() && !q.is_zero());
    let k = f64q(q).log2().round() as i64;
    let two_k = if k >= 0 { Rational::from(Integer::from(2).pow(k as u64)) } else { Rational::new(Integer::from(1), Integer::from(2).pow((-k) as u64)) };
    let m = q / &two_k;
    let y = &(&m - &ri(1)) / &(&m + &ri(1));
    let lm = atanh_inv_series(&y, p, p + 16);
    &lm + &(ln2 * &bi(k, p))
}
fn atan_inv(x: &Rational, p: u32) -> RealBall {
    // alternating, decreasing terms (0<x<1): |tail| <= first omitted term
    let tol = Rational::new(Integer::from(1), Integer::from(2).pow((p + 16) as u64));
    let mut s = bi(0, p);
    let mut k = 0i64;
    loop {
        let t = &qpow(x, (2 * k + 1) as u32) / &ri(2 * k + 1);
        if t <= tol { return widen(&s, &t, p); }
        let tb = bq(&t, p);
        s = if k % 2 == 0 { &s + &tb } else { &s - &tb };
        k += 1;
    }
}
fn bernoulli() -> Vec<Rational> {
    // B_2..B_22
    vec![rq(1, 6), rq(-1, 30), rq(1, 42), rq(-1, 30), rq(5, 66), rq(-691, 2730), rq(7, 6), rq(-3617, 510), rq(43867, 798), rq(-174611, 330), rq(854513, 138)]
}
fn fact(n: i64) -> Rational { let mut r = ri(1); for i in 2..=n { r = &r * &ri(i); } r }
/// Euler-Maclaurin zeta(s), cut-off N, Bernoulli terms B2..B20, remainder bounded by |B22 term|
fn zeta_em(s: i64, n: i64, p: u32) -> RealBall {
    let b = bernoulli();
    let mut acc = bi(0, p);
    for k in 1..n { acc = &acc + &bq(&Rational::new(Integer::from(1), Integer::from(k).pow(s as u64)), p); }
    let nq = ri(n);
    let npow = |e: i64| -> Rational { if e >= 0 { qpow(&nq, e as u32) } else { &ri(1) / &qpow(&nq, (-e) as u32) } };
    acc = &acc + &bq(&(&npow(1 - s) / &ri(s - 1)), p);
    acc = &acc + &bq(&(&npow(-s) / &ri(2)), p);
    let poch = |m: i64| -> Rational { let mut r = ri(1); for i in 0..m { r = &r * &ri(s + i); } r };
    for k in 1..=10i64 {
        let t = &(&(&b[(k - 1) as usize] / &fact(2 * k)) * &poch(2 * k - 1)) * &npow(-s - 2 * k + 1);
        acc = &acc + &bq(&t, p);
    }
    let k = 11i64;
    let rem = (&(&(&b[(k - 1) as usize] / &fact(2 * k)) * &poch(2 * k - 1)) * &npow(-s - 2 * k + 1)).abs();
    widen(&acc, &rem, p)
}
fn euler_gamma_em(n: i64, ln2: &RealBall, p: u32) -> RealBall {
    // gamma = H_N - ln N - 1/(2N) + sum_{k=1..9} B_2k/(2k N^2k), remainder <= |B_20|/(20 N^20); N power of 2 (asserted)
    let b = bernoulli();
    let mut h = bi(0, p);
    for k in 1..=n { h = &h + &bq(&rq(1, k), p); }
    let lg = (n as f64).log2().round() as i64;
    assert_eq!(1i64 << lg, n);
    let mut g = &h - &(ln2 * &bi(lg, p));
    g = &g - &bq(&rq(1, 2 * n), p);
    for k in 1..=9i64 {
        g = &g + &bq(&(&b[(k - 1) as usize] / &(&ri(2 * k) * &qpow(&ri(n), (2 * k) as u32))), p);
    }
    let rem = (&b[9] / &(&ri(20) * &qpow(&ri(n), 20))).abs();
    widen(&g, &rem, p)
}
fn zeta3_apery(p: u32) -> RealBall {
    // zeta(3) = 5/2 sum (-1)^(n+1) / (n^3 C(2n,n)); alternating, decreasing
    let tol = Rational::new(Integer::from(1), Integer::from(2).pow((p + 16) as u64));
    let mut s = bi(0, p);
    let mut c = Integer::from(2);
    let mut n = 1i64;
    loop {
        let t = Rational::new(Integer::from(1), &Integer::from(n * n * n) * &c);
        if t <= tol { return &widen(&s, &t, p) * &bq(&rq(5, 2), p); }
        let tb = bq(&t, p);
        s = if n % 2 == 1 { &s + &tb } else { &s - &tb };
        c = &(&c * &Integer::from((2 * n + 1) * (2 * n + 2))) / &Integer::from((n + 1) * (n + 1));
        n += 1;
    }
}
fn constants(p: u32) -> K {
    let ln2_a = atanh_inv_series(&rq(1, 3), p, p + 16);
    let mut ln2_b = bi(0, p);
    let mut kk = 1i64;
    let ln2_b = loop {
        // sum_{k>=kk} 1/(k 2^k) <= 1/(kk 2^(kk-1))
        let tail = Rational::new(Integer::from(1), &Integer::from(kk) * &Integer::from(2).pow((kk - 1) as u64));
        if tail < Rational::new(Integer::from(1), Integer::from(2).pow((p + 16) as u64)) { break widen(&ln2_b, &tail, p); }
        ln2_b = &ln2_b + &bq(&Rational::new(Integer::from(1), &Integer::from(kk) * &Integer::from(2).pow(kk as u64)), p);
        kk += 1;
    };
    let pi = &(&atan_inv(&rq(1, 5), p) * &bi(16, p)) - &(&atan_inv(&rq(1, 239), p) * &bi(4, p));
    let gamma = euler_gamma_em(256, &ln2_a, p);
    let gamma_b = euler_gamma_em(128, &ln2_a, p);
    let pi2 = &pi * &pi;
    let z2 = &pi2 / &bi(6, p);
    let z4 = &(&pi2 * &pi2) / &bi(90, p);
    let z3 = zeta3_apery(p);
    let z5 = zeta_em(5, 128, p);
    let z5b = zeta_em(5, 64, p);
    let z3b = zeta_em(3, 128, p);
    let z2b = zeta_em(2, 128, p);
    let z4b = zeta_em(4, 128, p);
    // MPFR constants (Numerica Float): estimated cross-check only, never used in any enclosure
    let fz = Float::with_val(p, 0i64);
    let mp_tol = Rational::new(Integer::from(1), Integer::from(2).pow((p - 8) as u64));
    let est = |b: &RealBall, f: Float| -> bool { let d = (&b.center.to_rational() - &f.to_rational()).abs(); d <= &brad(b) + &mp_tol };
    let checks = vec![
        ("ln2_two_series_intersect", !bdisjoint(&ln2_a, &ln2_b)),
        ("gamma_EM_N256_vs_N128_intersect", !bdisjoint(&gamma, &gamma_b)),
        ("zeta3_apery_vs_EM_intersect", !bdisjoint(&z3, &z3b)),
        ("zeta5_EM_N128_vs_N64_intersect", !bdisjoint(&z5, &z5b)),
        ("zeta2_pi2over6_vs_EM_intersect", !bdisjoint(&z2, &z2b)),
        ("zeta4_pi4over90_vs_EM_intersect", !bdisjoint(&z4, &z4b)),
        ("estimated_mpfr_euler_within", est(&gamma, fz.euler())),
        ("estimated_mpfr_pi_within", est(&pi, fz.pi())),
        ("estimated_mpfr_log2_within", est(&ln2_a, Float::with_val(p, 2i64).log())),
    ];
    let ok = checks.iter().all(|c| c.1);
    let diag = json!({
        "checks": checks.iter().map(|(n, v)| (n.to_string(), json!(v))).collect::<BTreeMap<_, _>>(),
        "gamma_E": emit_ball(&gamma), "pi": emit_ball(&pi), "ln2": emit_ball(&ln2_a), "zeta2": emit_ball(&z2), "zeta3": emit_ball(&z3), "zeta4": emit_ball(&z4), "zeta5": emit_ball(&z5),
        "methods_and_tail_bounds": {
            "gamma_E": "Euler-Maclaurin N=256 with B2..B18; remainder bounded by |B20|/(20 N^20) (first omitted term; completely monotone digamma kernel); cross N=128",
            "pi": "Machin 16 atan(1/5) - 4 atan(1/239); alternating decreasing series, tail <= first omitted term < 2^-(p+16)",
            "ln2": "2 atanh(1/3), geometric tail 2 ybar^(2J+1)/((2J+1)(1-ybar^2)) < 2^-(p+16); cross sum 1/(k 2^k) with tail 1/(K 2^(K-1))",
            "zeta2,zeta4": "pi^2/6, pi^4/90 from the pi enclosure; cross Euler-Maclaurin N=128",
            "zeta3": "Apery 5/2 sum (-1)^(n+1)/(n^3 C(2n,n)), alternating decreasing, tail <= first omitted term; cross Euler-Maclaurin N=128",
            "zeta5": "Euler-Maclaurin N=128 with B2..B20, remainder |B22| (5)_21 N^(-26)/22!; cross N=64",
            "fixed_cutoff_note": "EM cutoffs are fixed; the remainder bounds (not the working precision) limit gamma_E and zeta5 accuracy; their radii are part of the emitted intervals"
        }
    });
    K { gamma, pi, ln2: ln2_a, z: [bi(0, p), bi(0, p), z2, z3, z4, z5], diag, ok }
}

// ------------------------------------------------------------------ Gamma(n0 + c e) as a Laurent jet
fn gamma_l(n0: i64, c: i64, k: &K, p: u32) -> Lr {
    if c == 0 { assert!(n0 >= 1); return lj(jconst(C::q(&fact(n0 - 1), p), p)); }
    let cr = ri(c);
    let mut f = jzero(p);
    // log Gamma(1+x) = -gamma x + sum_{m>=2} (-1)^m zeta(m) x^m / m, x = c e: exact Taylor coefficients; degrees >= L are
    // never needed because only jets of degree < L are formed and all operations are truncated-polynomial exact
    f[1] = C::r(&k.gamma * &bq(&(-cr.clone()), p), p);
    for m in 2..L {
        let sgn = if m % 2 == 0 { ri(1) } else { ri(-1) };
        let coef = &(&sgn * &qpow(&cr, m as u32)) / &ri(m as i64);
        f[m] = C::r(&k.z[m] * &bq(&coef, p), p);
    }
    let mut g = jexp0(&f, p);
    let mut v = 0;
    if n0 >= 1 {
        for j in 1..n0 { g = jmul(&g, &jlin(&ri(j), &cr, p), p); }
    } else {
        for j in n0..=0 {
            if j == 0 { v -= 1; g = jscale(&g, &C::q(&(&ri(1) / &cr), p)); } else { g = jmul(&g, &jinv(&jlin(&ri(j), &cr, p), p), p); }
        }
    }
    Lr { v, j: g }
}

// ------------------------------------------------------------------ 2F1 jets with rigorous tail
#[derive(Clone, Copy)]
struct Par { a0: i64, a1: i64 }
struct Hyp { jet: J, n: usize, tail: Rational, ratio: Rational }
fn hyp2f1(a: Par, b: Par, c: Par, z: &RealBall, rho: &Rational, tol: &Rational, nmin: usize, p: u32) -> Result<Hyp, String> {
    let zub = babs_ub(z);
    if zub >= ri(1) { return Err("refused: |z|>=1, geometric majorant cannot certify".into()); }
    let mut t = jconst(C::q(&ri(1), p), p);
    let mut sum = jzero(p);
    let mut mb = bi(1, p); // bound on max_{|e|=rho} |t_n(e)|
    let zc = C::r(z.clone(), p);
    let alpha = &ri(a.a0) + &(&ri(a.a1.abs()) * rho);
    let beta = &ri(b.a0) + &(&ri(b.a1.abs()) * rho);
    let gam = &ri(c.a0) - &(&ri(c.a1.abs()) * rho);
    let mut n = 0usize;
    loop {
        let nn = n as i64;
        if nn >= a.a0.abs() && nn >= b.a0.abs() && n >= nmin {
            let ng = &ri(nn) + &gam;
            if ng.is_negative() || ng.is_zero() { return Err("C+n not bounded away from 0 on circle".into()); }
            let r1 = qmax(ri(1), &(&ri(nn) + &alpha) / &ng);
            let r2 = qmax(ri(1), &(&ri(nn) + &beta) / &ri(nn + 1));
            let r = &(&zub * &r1) * &r2;
            if r < ri(1) {
                let tail = &bhi(&mb) / &(&ri(1) - &r);
                let coeff_bound = &tail / &qpow(rho, (L - 1) as u32);
                if coeff_bound <= *tol || bexact_zero(&mb) {
                    let jet = sum.iter().enumerate().map(|(kk, x)| {
                        let tb = &tail / &qpow(rho, kk as u32);
                        C { re: widen(&x.re, &tb, p), im: x.im.clone() }
                    }).collect();
                    return Ok(Hyp { jet, n, tail: coeff_bound, ratio: r });
                }
            } else if n > 20000 {
                return Err(format!("refused: tail ratio bound {} >= 1", dec_dir(&r, false, 6)));
            }
        }
        if n > 20000 { return Err("no convergence".into()); }
        sum = jadd(&sum, &t);
        let fa = jlin(&ri(a.a0 + nn), &ri(a.a1), p);
        let fb = jlin(&ri(b.a0 + nn), &ri(b.a1), p);
        let fc = jinv(&jlin(&ri(c.a0 + nn), &ri(c.a1), p), p);
        t = jmul(&jmul(&jmul(&t, &fa, p), &fb, p), &fc, p);
        t = jscale(&t, &zc.mul(&C::q(&rq(1, nn + 1), p)));
        let ma = &ri((a.a0 + nn).abs()) + &(&ri(a.a1.abs()) * rho);
        let mbb = &ri((b.a0 + nn).abs()) + &(&ri(b.a1.abs()) * rho);
        let mc = &ri((c.a0 + nn).abs()) - &(&ri(c.a1.abs()) * rho);
        if mc.is_negative() || mc.is_zero() { return Err("C+n vanishes on circle".into()); }
        mb = &(&mb * &bq(&(&(&ma * &mbb) / &(&mc * &ri(nn + 1))), p)) * &bq(&zub, p);
        n += 1;
    }
}

// ------------------------------------------------------------------ kinematics and integrals
struct Kin { s: Rational, ls1: RealBall, z: RealBall }
fn kin(s: &Rational, k: &K, p: u32) -> Kin {
    let one_s = &ri(1) - s;
    let ls1 = if s.is_zero() { bi(0, p) } else { ln_q(&one_s, &k.ln2, p) };
    let z = bq(&(s / &(s - &ri(1))), p);
    Kin { s: s.clone(), ls1, z }
}
struct Ctx<'a> { k: &'a K, p: u32, rho: Rational, tol: Rational, nmin: &'a BTreeMap<String, usize>, used: BTreeMap<String, Value>, ns: BTreeMap<String, usize> }
impl<'a> Ctx<'a> {
    fn hyp(&mut self, label: &str, a: Par, b: Par, c: Par, z: &RealBall) -> Result<J, String> {
        let nmin = *self.nmin.get(label).unwrap_or(&0);
        let h = hyp2f1(a, b, c, z, &self.rho, &self.tol, nmin, self.p)?;
        self.used.insert(label.into(), json!({"terms": h.n, "tail_coeff_abs_ub": dec_dir(&h.tail, true, 3), "ratio_ub": dec_dir(&h.ratio, true, 6),
            "params": [[a.a0, a.a1], [b.a0, b.a1], [c.a0, c.a1]]}));
        self.ns.insert(label.into(), h.n);
        Ok(h.jet)
    }
}
fn qpowi(x: &Rational, k: i64) -> Rational { if k >= 0 { qpow(x, k as u32) } else { &ri(1) / &qpow(x, (-k) as u32) } }
/// (1-s)^{-A} F(A, C-B; C; z)  [R1]   or   (1-s)^{-B} F(C-A, B; C; z)  [R2],  z = s/(s-1)
fn pfaff(cx: &mut Ctx, tag: &str, route: u8, a: Par, b: Par, c: Par, kn: &Kin) -> Result<J, String> {
    let p = cx.p;
    let (pre, x, y) = match route { 1 => (a, a, Par { a0: c.a0 - b.a0, a1: c.a1 - b.a1 }), _ => (b, Par { a0: c.a0 - a.a0, a1: c.a1 - a.a1 }, b) };
    let one_s = &ri(1) - &kn.s;
    let cst = C::q(&qpowi(&one_s, -pre.a0), p);
    let ex = jexp_lin(&C::r(&kn.ls1 * &bi(-pre.a1, p), p), p);
    let f = cx.hyp(&format!("{tag}/R{route}"), x, y, c, &kn.z)?;
    Ok(jmul(&jscale(&ex, &cst), &f, p))
}
fn e_pow(m: i64, cx: &Ctx) -> J { jexp_lin(&C::r(&cx.k.gamma * &bi(m, cx.p), cx.p), cx.p) } // exp(m gamma e)
fn tadpole(cx: &Ctx) -> Lr {
    // T = E Gamma(1+e)/(e(1-e))
    let p = cx.p;
    let g = gamma_l(1, 1, cx.k, p);
    let mut t = lmul(&lj(e_pow(1, cx)), &g, p);
    t = ldiv(&t, &lj(jlin(&ri(1), &ri(-1), p)), p);
    t.v -= 1;
    t
}
/// bubble: E Gamma(e)/(1-e) * F(e,1;2-e;s)
fn bubble(cx: &mut Ctx, tag: &str, route: u8, kn: &Kin) -> Result<Lr, String> {
    let p = cx.p;
    let pre = ldiv(&lmul(&lj(e_pow(1, cx)), &gamma_l(0, 1, cx.k, p), p), &lj(jlin(&ri(1), &ri(-1), p)), p);
    let (a, b, c) = (Par { a0: 0, a1: 1 }, Par { a0: 1, a1: 0 }, Par { a0: 2, a1: -1 });
    let f = if route == 3 { r3_real(cx, tag, kn)? } else { pfaff(cx, tag, route, a, b, c, kn)? };
    Ok(lmul(&pre, &lj(f), p))
}
/// R3 at s<0: (1-s)^{-e} [ G z^{e-1} - (1-z)^{1-e} F(2-2e,1;2-e;1-z) ],  1-z = 1/(1-s), ln z = ln(-s) - ln(1-s)
fn r3_real(cx: &mut Ctx, tag: &str, kn: &Kin) -> Result<J, String> {
    let p = cx.p;
    let k = cx.k;
    let one_s = &ri(1) - &kn.s;
    let zq = &kn.s / &(&kn.s - &ri(1));
    let lz = &ln_q(&(-kn.s.clone()), &k.ln2, p) - &kn.ls1;
    let g = ldiv(&lmul(&gamma_l(2, -1, k, p), &gamma_l(1, -1, k, p), p), &gamma_l(2, -2, k, p), p);
    assert_eq!(g.v, 0);
    let t1 = jscale(&jmul(&g.j, &jexp_lin(&C::r(lz, p), p), p), &C::q(&(&ri(1) / &zq), p));
    let w = bq(&(&ri(1) / &one_s), p);
    let f2 = cx.hyp(&format!("{tag}/R3"), Par { a0: 2, a1: -2 }, Par { a0: 1, a1: 0 }, Par { a0: 2, a1: -1 }, &w)?;
    let t2 = jscale(&jmul(&jexp_lin(&C::r(kn.ls1.clone(), p), p), &f2, p), &C::q(&(&ri(1) / &one_s), p));
    let pf = jexp_lin(&C::r(-kn.ls1.clone(), p), p);
    Ok(jmul(&pf, &jsub(&t1, &t2), p))
}
/// above-cut bubble hypergeometric factor at u>2 (series argument w = -1/(u-1), |w|<1), prescription sigma (+1: u+i0, -1: u-i0), via Pfaff + connection formula.
/// Sign rule: 1-u-i sigma 0 has log ln(u-1) - i sigma pi, hence Im of the order -1 coefficient of T*B is +sigma pi (u-1)/u.
fn r3_above(cx: &mut Ctx, tag: &str, u: &Rational, sigma: i64) -> Result<J, String> {
    let p = cx.p;
    let k = cx.k;
    let um1 = u - &ri(1);
    let lum1 = ln_q(&um1, &k.ln2, p);
    let lz = &ln_q(u, &k.ln2, p) - &lum1;
    let ipi = |sg: i64| C { re: bi(0, p), im: &k.pi * &bi(sg, p) };
    let pf = jexp_lin(&C::r(-lum1.clone(), p).add(&ipi(sigma)), p);
    let g = ldiv(&lmul(&gamma_l(2, -1, k, p), &gamma_l(1, -1, k, p), p), &gamma_l(2, -2, k, p), p);
    let zq = u / &um1;
    let t1 = jscale(&jmul(&g.j, &jexp_lin(&C::r(lz, p), p), p), &C::q(&(&ri(1) / &zq), p));
    let w = bq(&(-(&ri(1) / &um1)), p);
    let f2 = cx.hyp(&format!("{tag}/R3above"), Par { a0: 2, a1: -2 }, Par { a0: 1, a1: 0 }, Par { a0: 2, a1: -1 }, &w)?;
    let ph = jexp_lin(&C::r(lum1, p).sub(&ipi(sigma)), p);
    let t2 = jscale(&jmul(&ph, &f2, p), &C::q(&(&ri(1) / &um1), p));
    Ok(jmul(&pf, &jadd(&t1, &t2), p))
}
/// sunrise S(a,b,c) with massless powers a,b and massive power c
fn sunrise(cx: &mut Ctx, tag: &str, route: u8, a: i64, b: i64, c: i64, kn: &Kin) -> Result<Lr, String> {
    let p = cx.p;
    let k = cx.k;
    let sign = if (a + b + c) % 2 == 0 { 1 } else { -1 };
    let mut num = lmul(&lj(e_pow(2, cx)), &gamma_l(a + b - 2, 1, k, p), p);
    num = lmul(&num, &gamma_l(2 - a, -1, k, p), p);
    num = lmul(&num, &gamma_l(2 - b, -1, k, p), p);
    num = lmul(&num, &gamma_l(a + b + c - 4, 2, k, p), p);
    let den_int = &(&fact(a - 1) * &fact(b - 1)) * &fact(c - 1);
    let mut r = ldiv(&num, &gamma_l(2, -1, k, p), p);
    r.j = jscale(&r.j, &C::q(&(&ri(sign) / &den_int), p));
    let (pa, pb, pc) = (Par { a0: a + b + c - 4, a1: 2 }, Par { a0: a + b - 2, a1: 1 }, Par { a0: 2, a1: -1 });
    let f = pfaff(cx, tag, route, pa, pb, pc, kn)?;
    Ok(lmul(&r, &lj(f), p))
}
fn master(cx: &mut Ctx, label: &str, tag: &str, route: u8, kn: &Kin) -> Result<Lr, String> {
    let p = cx.p;
    match label {
        "tadpole_sq" => { let t = tadpole(cx); Ok(lmul(&t, &t, p)) }
        "tadpole_x_bubble" => { let t = tadpole(cx); let b = bubble(cx, tag, route, kn)?; Ok(lmul(&t, &b, p)) }
        "sunrise_111" => sunrise(cx, tag, route, 1, 1, 1, kn),
        "sunrise_211" => sunrise(cx, tag, route, 2, 1, 1, kn),
        _ => Err("label".into()),
    }
}

// ------------------------------------------------------------------ reporting helpers
fn emit_laurent(l: &Lr, p: u32) -> Value {
    let mut m = serde_json::Map::new();
    for o in -4..=3 {
        let mut v = emit_c(&lcoef(l, o, p));
        if o < l.v { v["structural_zero"] = json!("below exact valuation"); }
        m.insert(o.to_string(), v);
    }
    Value::Object(m)
}
fn coeffs_intersect(a: &Lr, b: &Lr, p: u32) -> bool {
    (-4..=3).all(|o| { let (x, y) = (lcoef(a, o, p), lcoef(b, o, p)); !bdisjoint(&x.re, &y.re) && !bdisjoint(&x.im, &y.im) })
}
/// exact target: half-width <= 1e-30 and half-width <= 1e-30 * dist(enclosure, 0), Re orders -2..3
fn target_met(a: &Lr, p: u32) -> bool {
    (-2..=3).all(|o| {
        let c = lcoef(a, o, p);
        let hw = bhw(&c.re);
        let t = p10(-30);
        match dist0(&blo(&c.re), &bhi(&c.re)) { Some(d) => hw <= t && hw <= &t * &d, None => false }
    })
}

struct Run { norm: BTreeMap<String, Lr>, raw: BTreeMap<String, Lr>, controls: Vec<(String, bool, Value)>, ns: BTreeMap<String, usize>, out: Value }

fn solve_at(p: u32, tol: Rational, nmin: &BTreeMap<String, usize>, s: &Rational, u: &Rational) -> Result<Run, String> {
    let k = constants(p);
    let mut cx = Ctx { k: &k, p, rho: ri(1), tol, nmin, used: BTreeMap::new(), ns: BTreeMap::new() };
    let kn = kin(s, &k, p);
    let mut controls: Vec<(String, bool, Value)> = vec![];
    controls.push(("C_constants".into(), k.ok, json!(null)));
    let mut norm = BTreeMap::new();
    let mut raw = BTreeMap::new();
    let mut endpoints = serde_json::Map::new();
    let mut routes_out = serde_json::Map::new();
    let em2 = lj(e_pow(-2, &cx));
    for label in LABELS {
        let nr: Vec<u8> = match label { "tadpole_sq" => vec![1], "tadpole_x_bubble" => vec![1, 2, 3], _ => vec![1, 2] };
        let mut rs = vec![];
        for r in &nr { rs.push(master(&mut cx, label, label, *r, &kn)?); }
        let all_int = rs.iter().all(|x| rs.iter().all(|y| coeffs_intersect(x, y, p)));
        if nr.len() > 1 { controls.push((format!("C_routes/{label}"), all_int, json!({"routes": nr}))); }
        let m = rs[0].clone();
        controls.push((format!("C_valuation_minus2/{label}"), m.v == -2, json!(m.v)));
        let rw = lmul(&m, &em2, p);
        endpoints.insert(label.into(), json!({"normalized": emit_laurent(&m, p), "raw": emit_laurent(&rw, p), "primary_route": "R1"}));
        let mut ro = serde_json::Map::new();
        for (i, r) in nr.iter().enumerate().skip(1) { ro.insert(format!("R{r}"), emit_laurent(&rs[i], p)); }
        routes_out.insert(label.into(), Value::Object(ro));
        raw.insert(label.to_string(), rw);
        norm.insert(label.to_string(), m);
    }
    // leading exact rationals (normalized and raw agree at order -2)
    let lead = [("tadpole_sq", rq(1, 1)), ("tadpole_x_bubble", rq(1, 1)), ("sunrise_111", rq(1, 2)), ("sunrise_211", rq(-1, 2))];
    for (label, v) in &lead {
        let c = lcoef(&norm[*label], -2, p);
        let cr = lcoef(&raw[*label], -2, p);
        controls.push((format!("C_leading/{label}"), bcontains_q(&c.re, v) && bcontains_q(&cr.re, v) && !bcontains_q(&c.re, &ri(0)), json!({"expected": emit_exact(v)})));
    }
    // closed forms at order -1 (and tadpole_sq order 0), normalized
    let x = &bq(&(&(&ri(1) - s) / s), p) * &kn.ls1; // X = (1-s) ln(1-s)/s
    let cf: Vec<(&str, i32, RealBall)> = vec![
        ("tadpole_sq", -1, bi(2, p)),
        ("tadpole_sq", 0, &bi(3, p) + &k.z[2]),
        ("tadpole_x_bubble", -1, &bi(3, p) + &x),
        ("sunrise_111", -1, bq(&(&rq(3, 2) - &(s / &ri(4))), p)),
        ("sunrise_211", -1, &bq(&rq(-3, 2), p) - &x),
    ];
    for (label, o, v) in &cf {
        let c = lcoef(&norm[*label], *o, p);
        controls.push((format!("C_closed/{label}/{o}"), !bdisjoint(&c.re, v), json!({"closed_form": emit_ball(v)})));
    }
    // s = 0 control: F = 1 so only the Gamma prefactor remains
    let k0 = kin(&ri(0), &k, p);
    let s0_expect = [("tadpole_sq", rq(2, 1)), ("tadpole_x_bubble", rq(2, 1)), ("sunrise_111", rq(3, 2)), ("sunrise_211", rq(-1, 2))];
    for (label, v) in &s0_expect {
        let m0 = master(&mut cx, label, &format!("s0/{label}"), 1, &k0).map_err(|e| format!("s0 {label}: {e}"))?;
        let c = lcoef(&m0, -1, p);
        let vacuum = *label == "tadpole_sq";
        let differs = (-2..=3).any(|o| bdisjoint(&lcoef(&m0, o, p).re, &lcoef(&norm[*label], o, p).re));
        controls.push((format!("C_s0/{label}"), bcontains_q(&c.re, v) && (vacuum || differs),
            json!({"order_-1_expected": emit_exact(v), "s_dependence_detected": differs, "s_dependence_required": !vacuum})));
    }
    // dot symmetry and moved dot
    let s121 = sunrise(&mut cx, "S121", 1, 1, 2, 1, &kn)?;
    controls.push(("C_dot_symmetry_S121_eq_S211".into(), coeffs_intersect(&s121, &norm["sunrise_211"], p), json!(null)));
    let s112 = sunrise(&mut cx, "S112", 1, 1, 1, 2, &kn)?;
    let s112b = sunrise(&mut cx, "S112", 2, 1, 1, 2, &kn)?;
    let c112 = lcoef(&s112, -1, p);
    let md = bcontains_q(&c112.re, &rq(1, 2)) && bcontains_q(&lcoef(&s112, -2, p).re, &rq(1, 2))
        && bdisjoint(&c112.re, &lcoef(&norm["sunrise_211"], -1, p).re) && bdisjoint(&c112.re, &lcoef(&norm["sunrise_111"], -1, p).re)
        && coeffs_intersect(&s112, &s112b, p);
    controls.push(("C_moved_dot_S112".into(), md, json!({"S112": emit_laurent(&s112, p)})));
    // above-cut signed control at u > 2
    let mut above = serde_json::Map::new();
    let mut ok_above = true;
    let mut im_by_sigma: Vec<RealBall> = vec![];
    for sigma in [1i64, -1] {
        let t = tadpole(&cx);
        let pre = ldiv(&lmul(&lj(e_pow(1, &cx)), &gamma_l(0, 1, &k, p), p), &lj(jlin(&ri(1), &ri(-1), p)), p);
        let f = r3_above(&mut cx, &format!("above{sigma}"), u, sigma)?;
        let full = lmul(&t, &lmul(&pre, &lj(f), p), p);
        let im_m2 = lcoef(&full, -2, p).im;
        let c1 = lcoef(&full, -1, p);
        let expect_im = &k.pi * &bq(&(&(&ri(sigma) * &(u - &ri(1))) / u), p); // +sigma pi (u-1)/u
        let re_closed = &bi(3, p) + &(&bq(&(&(&ri(1) - u) / u), p) * &ln_q(&(u - &ri(1)), &k.ln2, p));
        let sign_ok = if sigma == 1 { blo(&c1.im) > ri(0) } else { bhi(&c1.im) < ri(0) };
        let ok = bcontains_q(&im_m2, &ri(0)) && !bdisjoint(&c1.im, &expect_im) && sign_ok && !bdisjoint(&c1.re, &re_closed);
        ok_above &= ok;
        im_by_sigma.push(c1.im.clone());
        above.insert(if sigma == 1 { "plus_i0".into() } else { "minus_i0".into() }, json!({"ok": ok,
            "sign_rule": if sigma == 1 { "u+i0: Im order -1 = +pi(u-1)/u > 0" } else { "u-i0: Im order -1 = -pi(u-1)/u < 0" },
            "order_-2_im": emit_ball(&im_m2), "order_-1": emit_c(&c1),
            "expected_im_order_-1": emit_ball(&expect_im), "expected_re_order_-1": emit_ball(&re_closed)}));
    }
    let conj = !bdisjoint(&im_by_sigma[0], &(-im_by_sigma[1].clone()));
    above.insert("conjugate_intersect".into(), json!(conj));
    let zu = bq(&(u / &(u - &ri(1))), p);
    let refused = hyp2f1(Par { a0: 0, a1: 1 }, Par { a0: 1, a1: -1 }, Par { a0: 2, a1: -1 }, &zu, &ri(1), &cx.tol, 0, p).is_err();
    above.insert("series_route_refused_above_cut".into(), json!(refused));
    controls.push(("C_above_cut".into(), ok_above && conj && refused, Value::Object(above)));
    let target = LABELS.iter().all(|l| target_met(&norm[*l], p) && target_met(&raw[*l], p));
    let out = json!({
        "endpoints": Value::Object(endpoints), "secondary_routes": Value::Object(routes_out),
        "series": cx.used.clone(), "constants": k.diag.clone(), "target_1e-30_exact_met": target,
        "controls": controls.iter().map(|(n, b, v)| (n.clone(), json!({"pass": b, "detail": v}))).collect::<BTreeMap<_, _>>(),
    });
    let ns = cx.ns.clone();
    Ok(Run { norm, raw, controls, ns, out })
}

/// serialization falsifiers evaluated before writing (string level); the emitted values are re-checked after read-back
fn ser_falsifiers(s: &Rational) -> (bool, Value) {
    let mut ok = true;
    let mut out = serde_json::Map::new();
    for (name, x) in [("neg_nongrid_minus_one_third", rq(-1, 3)), ("neg_nongrid_s", s.clone())] {
        let (lo, hi) = (dec(&dec_dir(&x, false, SIG)), dec(&dec_dir(&x, true, SIG)));
        let strict = lo < x && x < hi;
        let (llo, lhi) = (dec_legacy(&x, false, SIG), dec_legacy(&x, true, SIG));
        let legacy_contains = dec(&llo) <= x && x <= dec(&lhi);
        ok &= strict && !legacy_contains;
        out.insert(name.into(), json!({"value": emit_exact(&x), "interval": emit_iv(&x, &x), "strict_containment": strict,
            "legacy_rule_lower_string": llo, "legacy_rule_upper_string": lhi, "legacy_rule_contains_value": legacy_contains, "falsifier_live": !legacy_contains}));
    }
    let mut grid = vec![];
    for x in [rq(-3, 2), rq(-1, 2), rq(5, 4), ri(-1000)] {
        let e = dec(&dec_dir(&x, false, SIG)) == x && dec(&dec_dir(&x, true, SIG)) == x;
        ok &= e;
        grid.push(json!({"value": emit_exact(&x), "interval": emit_iv(&x, &x), "exact_both_ends": e}));
    }
    out.insert("exact_grid".into(), json!(grid));
    let z = dec_dir(&ri(0), false, SIG) == "0" && dec_dir(&ri(0), true, SIG) == "0";
    ok &= z;
    out.insert("zero".into(), json!({"interval": emit_iv(&ri(0), &ri(0)), "both_ends_literal_0": z}));
    let mut neg = vec![];
    for x in [rq(1, 3), -s.clone()] {
        let a = dec_dir(&(-x.clone()), false, SIG) == format!("-{}", dec_dir(&x, true, SIG));
        let b = dec_dir(&(-x.clone()), true, SIG) == format!("-{}", dec_dir(&x, false, SIG));
        ok &= a && b;
        neg.push(json!({"value": emit_exact(&x), "symmetric": a && b}));
    }
    out.insert("negation_symmetry".into(), json!(neg));
    let mut cross = serde_json::Map::new();
    for p in [256u32, 384] {
        let b = bq(&rq(-1, 3), p);
        let c = bcontains_q(&b, &rq(-1, 3));
        ok &= c;
        cross.insert(format!("p{p}"), json!({"ball": emit_ball(&b), "contains_minus_one_third": c}));
    }
    out.insert("cross_precision_minus_one_third".into(), Value::Object(cross));
    (ok, Value::Object(out))
}

/// full analytic computation at exact (s, u); returns the document (no timings) and the pre-serialization pass flag
pub fn analytic(s: &Rational, u: &Rational) -> Result<(Value, bool), String> {
    if !(s < &ri(0)) || !(u > &ri(2)) { return Err("kinematics outside validated domain (need s<0, u>2)".into()); }
    let _ = reg_take();
    let (ser_ok, ser) = ser_falsifiers(s);
    let none = BTreeMap::new();
    let r1 = solve_at(256, p10(-45), &none, s, u)?;
    let nmin2: BTreeMap<String, usize> = r1.ns.iter().map(|(k, v)| (k.clone(), v + 64)).collect();
    let r2 = solve_at(384, p10(-60), &nmin2, s, u)?;
    let mut prec = serde_json::Map::new();
    let mut prec_ok = true;
    for label in LABELS {
        for (conv, a, b) in [("normalized", &r1.norm[label], &r2.norm[label]), ("raw", &r1.raw[label], &r2.raw[label])] {
            let inter = coeffs_intersect(a, b, 256);
            let shrink = (-2..=3).all(|o| bhw(&lcoef(b, o, 384).re) <= bhw(&lcoef(a, o, 256).re));
            prec_ok &= inter && shrink;
            prec.insert(format!("{label}/{conv}"), json!({"intersect": inter, "half_width_not_larger_p384": shrink}));
        }
    }
    let mut failed: Vec<String> = vec![];
    for (tag, r) in [("p256", &r1), ("p384", &r2)] { for c in &r.controls { if !c.1 { failed.push(format!("{tag}/{}", c.0)); } } }
    if !ser_ok { failed.push("serialization_falsifiers".into()); }
    if !prec_ok { failed.push("C_precision".into()); }
    let target = r2.out["target_1e-30_exact_met"].as_bool() == Some(true);
    if !target { failed.push("target_1e-30_p384".into()); }
    let pass = failed.is_empty();
    let doc = json!({
        "schema": SCHEMA,
        "pass_pre_serialization": pass, "failed": failed,
        "kinematics": {"s": emit_exact(s), "u_above_cut_control": emit_exact(u)},
        "labels": {"tadpole_sq": "T^2", "tadpole_x_bubble": "T * E Gamma(e)/(1-e) * 2F1(e,1;2-e;s)",
                   "sunrise_111": "S(1,1,1)", "sunrise_211": "S(2,1,1), dot on a massless line",
                   "T": "E Gamma(1+e)/(e(1-e)), E = exp(gamma_E e)",
                   "S(a,b,c)": "(-1)^(a+b+c) E^2 Gamma(h)Gamma(d-a)Gamma(d-b)Gamma(h+c-d)/[Gamma(a)Gamma(b)Gamma(c)Gamma(d)] 2F1(h+c-d,h;d;s), h=a+b-d"},
        "conventions": {"measure": "per loop d^D l/(i pi^(D/2)), propagators 1/(q^2-m^2+i0)^nu, D=4-2e, d=2-e, m=1, mu=m",
                        "normalized": "N(e) = exp(2 gamma_E e) * raw(e)", "raw": "unnormalized integral in the measure above, principal sheet +i0",
                        "sheet": "s<1: real coefficients, both prescriptions agree; Im enclosures are exact zero in arithmetic"},
        "serialization": {"rule": "lo = largest SIG-digit decimal <= internal lower bound, hi = smallest >= internal upper bound (true floor/ceil, sign-correct); center = nearest (SIG+2)-digit decimal of the exact midpoint with reported rounding; radius_out = upward 3-digit decimal of max(center-lo, hi-center) over the internal bounds",
                          "significant_digits": SIG, "falsifiers_pass": ser_ok, "falsifiers": ser},
        "precision_gate": {"pass": prec_ok, "per_master": Value::Object(prec)},
        "p256": r1.out, "p384": r2.out,
        "primary": "p384 endpoints are the reported enclosures; p256 is the independent-precision control",
        "rigour": {"enclosures": "RealBall directed rounding on exact rational inputs; series tails by geometric majorant on |e|=1 with Cauchy coefficient bounds; constant remainders explicit",
                   "conditional": "Euler-Maclaurin remainder by first omitted term (standard theorem for completely monotone summands); MPFR comparisons are estimates only",
                   "exact_facts": "orders -4,-3 zero by valuation; Im zero for s<1; leading rationals and order -1 closed forms independent",
                   "f64_use": "only reduction/guess choices (ln argument scaling, decimal exponent start), each re-checked by exact rational inequalities"}
    });
    Ok((doc, pass))
}

/// re-verify every registered value after reading the serialized bytes back, plus parsed-level cross-precision and conjugate checks
pub fn readback_audit(bytes: &[u8], reg: &[Entry]) -> (bool, Value) {
    let v: Value = match serde_json::from_slice(bytes) { Ok(v) => v, Err(_) => return (false, json!({"error": "unparsable"})) };
    let mut found: BTreeMap<String, Value> = BTreeMap::new();
    let (mut stray, mut dup) = (0usize, 0usize);
    fn walk(v: &Value, found: &mut BTreeMap<String, Value>, stray: &mut usize, dup: &mut usize) {
        match v {
            Value::Object(o) => {
                if let Some(id) = o.get("ser_id").and_then(|x| x.as_str()) {
                    if found.insert(id.to_string(), v.clone()).is_some() { *dup += 1; }
                } else if o.contains_key("lo") || o.contains_key("hi") || o.contains_key("exact") { *stray += 1; }
                for x in o.values() { walk(x, found, stray, dup); }
            }
            Value::Array(a) => { for x in a { walk(x, found, stray, dup); } }
            _ => {}
        }
    }
    walk(&v, &mut found, &mut stray, &mut dup);
    let (mut n_iv, mut n_ex, mut f_cont, mut f_ord, mut f_ball, mut f_ex, mut missing, mut f_parse) = (0, 0, 0, 0, 0, 0, 0, 0);
    for e in reg {
        let Some(o) = found.get(&e.id) else { missing += 1; continue };
        if e.exact {
            n_ex += 1;
            match o["exact"].as_str().and_then(try_rat) { Some(q) => { if q != e.lo { f_ex += 1; } } None => f_parse += 1 }
            continue;
        }
        n_iv += 1;
        let g = |k: &str| o[k].as_str().and_then(try_dec);
        let (Some(lo), Some(hi), Some(c), Some(r)) = (g("lo"), g("hi"), g("center"), g("radius_out")) else { f_parse += 1; continue };
        if !(lo <= e.lo && e.hi <= hi) { f_cont += 1; }
        if lo > hi { f_ord += 1; }
        if r.is_negative() || !(&c - &r <= e.lo && e.hi <= &c + &r) { f_ball += 1; }
    }
    let unregistered = found.keys().filter(|k| !reg.iter().any(|e| &e.id == *k)).count();
    // parsed-level cross precision: every endpoint interval of p256 and p384 must intersect
    let pi = |x: &Value| -> Option<(Rational, Rational)> { Some((try_dec(x["lo"].as_str()?)?, try_dec(x["hi"].as_str()?)?)) };
    let (mut cp_n, mut cp_fail) = (0, 0);
    for l in LABELS { for conv in ["normalized", "raw"] { for o in -4..=3 { for comp in ["re", "im"] {
        cp_n += 1;
        let a = pi(&v["p256"]["endpoints"][l][conv][o.to_string()][comp]);
        let b = pi(&v["p384"]["endpoints"][l][conv][o.to_string()][comp]);
        match (a, b) { (Some((al, ah)), Some((bl, bh))) => { if ah < bl || bh < al { cp_fail += 1; } } _ => cp_fail += 1 }
    } } } }
    // parsed-level conjugate cut signs at both precisions
    let mut conj_ok = true;
    for p in ["p256", "p384"] {
        let ac = &v[p]["controls"]["C_above_cut"]["detail"];
        let plus = pi(&ac["plus_i0"]["order_-1"]["im"]);
        let minus = pi(&ac["minus_i0"]["order_-1"]["im"]);
        let ep = pi(&ac["plus_i0"]["expected_im_order_-1"]);
        let em = pi(&ac["minus_i0"]["expected_im_order_-1"]);
        conj_ok &= match (plus, minus, ep, em) {
            (Some((pl, ph)), Some((ml, mh)), Some((epl, eph)), Some((eml, emh))) =>
                pl > ri(0) && mh < ri(0) && epl > ri(0) && emh < ri(0) && !(ph < epl || eph < pl) && !(mh < eml || emh < ml) && !(-ml.clone() < pl || ph < -mh.clone()),
            _ => false,
        };
    }
    let ok = missing == 0 && stray == 0 && dup == 0 && unregistered == 0 && f_cont == 0 && f_ord == 0 && f_ball == 0 && f_ex == 0 && f_parse == 0 && cp_fail == 0 && conj_ok && !reg.is_empty();
    (ok, json!({"pass": ok, "registered": reg.len(), "intervals_checked": n_iv, "exact_checked": n_ex, "missing": missing, "stray_unregistered_objects": stray,
        "duplicate_ids": dup, "unregistered_ids": unregistered, "containment_failures": f_cont, "unordered_failures": f_ord, "center_radius_failures": f_ball,
        "exact_mismatches": f_ex, "parse_failures": f_parse, "cross_precision_pairs": cp_n, "cross_precision_disjoint_or_missing": cp_fail, "conjugate_cut_signs_ok": conj_ok,
        "rule": "parsed lo <= internal lo, internal hi <= parsed hi, parsed lo <= parsed hi, center - radius <= internal lo, internal hi <= center + radius, exact strings equal; every value at p256 and p384 including controls"}))
}

/// parse an exact kinematics fixture {"s": "p/q", "u": "p/q"}
pub fn read_fixture(bytes: &[u8]) -> Result<(Rational, Rational), String> {
    let v: Value = serde_json::from_slice(bytes).map_err(|_| "fixture unparsable".to_string())?;
    let g = |k: &str| v[k].as_str().and_then(try_rat).ok_or(format!("fixture field {k} missing or malformed"));
    Ok((g("s")?, g("u")?))
}

/// solve from fixture bytes: writes OUT (deterministic) and AUDIT; returns overall pass
pub fn solve_fixture(fixture: &[u8], out: &str, audit: &str) -> Result<bool, String> {
    let (s, u) = read_fixture(fixture)?;
    let (doc, pass) = analytic(&s, &u)?;
    let reg = reg_take();
    let text = serde_json::to_string_pretty(&doc).map_err(|e| e.to_string())? + "\n";
    std::fs::write(out, text.as_bytes()).map_err(|e| e.to_string())?;
    let back = std::fs::read(out).map_err(|e| e.to_string())?;
    let (rb_ok, rb) = readback_audit(&back, &reg);
    let digest = sha256_hex(&back);
    let all = pass && rb_ok && back == text.as_bytes();
    let a = json!({"schema": "sr15-analytic-four-readback-v2", "endpoints_sha256": digest, "pass_pre_serialization": pass, "readback": rb, "bytes_identical_after_write": back == text.as_bytes(), "pass": all});
    std::fs::write(audit, serde_json::to_string_pretty(&a).map_err(|e| e.to_string())? + "\n").map_err(|e| e.to_string())?;
    println!("pass={all} endpoints_sha256={digest}");
    Ok(all)
}

/// SHA-256 (FIPS 180-4), dependency-free
pub fn sha256_hex(bytes: &[u8]) -> String {
    let k: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3,
        0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
        0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13,
        0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
        0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3, 0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208,
        0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2];
    let mut h: [u32; 8] = [0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19];
    let mut m = bytes.to_vec();
    let bl = (bytes.len() as u64) * 8;
    m.push(0x80);
    while m.len() % 64 != 56 { m.push(0); }
    m.extend_from_slice(&bl.to_be_bytes());
    for ch in m.chunks(64) {
        let mut w = [0u32; 64];
        for i in 0..16 { w[i] = u32::from_be_bytes([ch[4 * i], ch[4 * i + 1], ch[4 * i + 2], ch[4 * i + 3]]); }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16].wrapping_add(s0).wrapping_add(w[i - 7]).wrapping_add(s1);
        }
        let mut v = h;
        for i in 0..64 {
            let s1 = v[4].rotate_right(6) ^ v[4].rotate_right(11) ^ v[4].rotate_right(25);
            let ch_ = (v[4] & v[5]) ^ (!v[4] & v[6]);
            let t1 = v[7].wrapping_add(s1).wrapping_add(ch_).wrapping_add(k[i]).wrapping_add(w[i]);
            let s0 = v[0].rotate_right(2) ^ v[0].rotate_right(13) ^ v[0].rotate_right(22);
            let maj = (v[0] & v[1]) ^ (v[0] & v[2]) ^ (v[1] & v[2]);
            let t2 = s0.wrapping_add(maj);
            v = [t1.wrapping_add(t2), v[0], v[1], v[2], v[3].wrapping_add(t1), v[4], v[5], v[6]];
        }
        for i in 0..8 { h[i] = h[i].wrapping_add(v[i]); }
    }
    h.iter().map(|x| format!("{x:08x}")).collect()
}
