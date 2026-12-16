//! emvs: rigorous exact-rational enclosures of the equal-unit-mass two-loop vacuum integrals (and the
//! one-loop tadpole) at the single fixed point eps = 1/10, D = 19/5, m^2 = 1, in the raw Minkowski
//! measure d^Dk/(i pi^(D/2)) per loop with propagators 1/(k^2 - m^2 + i0)^nu and no normalisation.
//!   emvs solve VACUUM.json AUDIT.json   two precision levels, controls, mutations; write (create_new), read back
//!   emvs verify VACUUM.json             strict parse, recompute both levels, exact containment, byte regeneration
//! Exit: 0 pass, 1 a control / read-back / verification failed, 2 usage or existing output,
//!       3 no Symbolica licence (silent), 5 error.
//! No floating point anywhere: Symbolica/Numerica Rational + Integer only; every inexact step rounds outward.
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::os::unix::fs::OpenOptionsExt;
use std::str::FromStr;
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational as Q;

const SIG: i64 = 90; // significant digits of emitted outward decimals
const WCAP: i64 = 600; // fixed-point digit cap
const NCAP: usize = 2000; // series-term cap
const KCAP: usize = 20000; // Gamma / exp / arctan loop cap
const ECAP: i64 = 1000; // decimal exponent cap (parse and format)
const LCAP: usize = 4000; // decimal string length cap
const FCAP: usize = 1_000_000; // document size cap (bytes)
const SCHEMA_V: &str = "sr16-vacuum-seeds-v1"; // identifier fixed by the expected output digest
const SCHEMA_A: &str = "equal-mass-vacuum-seeds-audit-v1";
const EPS: (i64, i64) = (1, 10);
type R<T> = Result<T, String>;

// ------------------------------------------------------------------ exact helpers
fn ri(i: i64) -> Q { Q::from(i) }
fn rq(n: i64, d: i64) -> Q { Q::new(Integer::from(n), Integer::from(d)) }
fn p10(e: i64) -> Q {
    if e >= 0 { Q::from(Integer::from(10).pow(e as u64)) } else { Q::new(Integer::from(1), Integer::from(10).pow((-e) as u64)) }
}
fn qpow(x: &Q, e: i64) -> Q { if e >= 0 { x.pow(e as u64) } else { x.inv().pow((-e) as u64) } }
fn qstr(q: &Q) -> String { format!("{}/{}", q.numerator_ref(), q.denominator_ref()) }
fn qmin(a: Q, b: Q) -> Q { if a <= b { a } else { b } }
fn qmax(a: Q, b: Q) -> Q { if a >= b { a } else { b } }
fn toi(q: &Q) -> R<i64> { if !q.is_integer() { return Err("not an integer".into()); } q.numerator().to_i64().ok_or("integer too large".into()) }
/// true floor (Numerica's Rational::floor truncates toward zero); invariant asserted exactly
fn floor_q(x: &Q) -> Integer {
    let t = x.floor();
    let n = if Q::from(t.clone()) > *x { &t - &Integer::from(1) } else { t };
    let nq = Q::from(n.clone());
    assert!(&nq <= x && x < &(&nq + &ri(1)), "floor invariant");
    n
}
fn ceil_q(x: &Q) -> Integer { -floor_q(&(-x.clone())) }
fn fact(n: i64) -> R<Q> {
    if !(0..=200).contains(&n) { return Err("factorial argument outside 0..200".into()); }
    let mut r = ri(1);
    for i in 2..=n { r = &r * &ri(i); }
    Ok(r)
}

// ------------------------------------------------------------------ outward intervals
#[derive(Clone, Debug)]
struct Iv { lo: Q, hi: Q }
impl Iv {
    fn ex(q: Q) -> Iv { Iv { lo: q.clone(), hi: q } }
    fn add(&self, o: &Iv) -> Iv { Iv { lo: &self.lo + &o.lo, hi: &self.hi + &o.hi } }
    fn neg(&self) -> Iv { Iv { lo: -self.hi.clone(), hi: -self.lo.clone() } }
    fn sub(&self, o: &Iv) -> Iv { self.add(&o.neg()) }
    fn mul(&self, o: &Iv) -> Iv {
        let c = [&self.lo * &o.lo, &self.lo * &o.hi, &self.hi * &o.lo, &self.hi * &o.hi];
        let mut lo = c[0].clone();
        let mut hi = c[0].clone();
        for v in &c[1..] { lo = qmin(lo, v.clone()); hi = qmax(hi, v.clone()); }
        Iv { lo, hi }
    }
    fn scale(&self, q: &Q) -> Iv {
        if *q >= ri(0) { Iv { lo: &self.lo * q, hi: &self.hi * q } } else { Iv { lo: &self.hi * q, hi: &self.lo * q } }
    }
    fn recip(&self) -> R<Iv> {
        if self.lo > ri(0) || self.hi < ri(0) { Ok(Iv { lo: self.hi.inv(), hi: self.lo.inv() }) } else { Err("division by interval containing 0".into()) }
    }
    fn div(&self, o: &Iv) -> R<Iv> { Ok(self.mul(&o.recip()?)) }
    fn snap(&self, w: i64) -> Iv {
        let s = p10(w);
        Iv { lo: &Q::from(floor_q(&(&self.lo * &s))) / &s, hi: &Q::from(ceil_q(&(&self.hi * &s))) / &s }
    }
    fn meets(&self, o: &Iv) -> bool { !(self.hi < o.lo || o.hi < self.lo) }
    fn within(&self, outer: &Iv) -> bool { outer.lo <= self.lo && self.hi <= outer.hi }
}

/// reliable significant digits: largest d <= 200 with (hi-lo) <= 10^-d min(|lo|,|hi|); 0 if sign not fixed
fn rel_digits(lo: &Q, hi: &Q) -> i64 {
    if !(lo <= hi) || (*lo <= ri(0) && *hi >= ri(0)) { return 0; }
    let m = qmin(lo.abs(), hi.abs());
    let wd = hi - lo;
    let mut d = 0;
    while d < 200 && wd <= &m * &p10(-(d + 1)) { d += 1; }
    d
}

// ------------------------------------------------------------------ decimal I/O
fn exp10(x: &Q) -> R<i64> {
    let a = x.abs();
    let mut e = a.numerator_ref().to_string().len() as i64 - a.denominator_ref().to_string().len() as i64;
    for _ in 0..8 {
        if p10(e) > a { e -= 1; } else if p10(e + 1) <= a { e += 1; } else {
            if e.abs() > ECAP { return Err("decimal exponent outside cap".into()); }
            return Ok(e);
        }
    }
    Err("exp10 did not settle".into())
}
fn fmt_scaled(n: &Integer, sh: i64) -> String {
    let neg = n.is_negative();
    let s = n.abs().to_string();
    let body = if sh <= 0 {
        format!("{}{}", s, "0".repeat((-sh) as usize))
    } else {
        let sh = sh as usize;
        let s = if s.len() <= sh { format!("{}{}", "0".repeat(sh - s.len() + 1), s) } else { s };
        let (a, b) = s.split_at(s.len() - sh);
        let b = b.trim_end_matches('0');
        if b.is_empty() { a.to_string() } else { format!("{a}.{b}") }
    };
    if neg && body != "0" { format!("-{body}") } else { body }
}
/// outward SIG-digit decimal: down = largest such decimal <= x, up = smallest >= x (true floor/ceil, sign-correct)
fn dec_dir(x: &Q, up: bool, sig: i64) -> R<String> {
    if x.is_zero() { return Ok("0".into()); }
    let sh = sig - 1 - exp10(x)?;
    let y = x * &p10(sh);
    let n = if up { ceil_q(&y) } else { floor_q(&y) };
    Ok(fmt_scaled(&n, sh))
}
/// exact value of a plain decimal string -?[0-9]+(.[0-9]+)? (the emitted format); None otherwise
fn plain_dec(s: &str) -> Option<Q> {
    if s.is_empty() || s.len() > LCAP { return None; }
    let m = s.strip_prefix('-').unwrap_or(s);
    let (ip, fp) = match m.find('.') { Some(i) => (&m[..i], &m[i + 1..]), None => (m, "") };
    if ip.is_empty() || !ip.bytes().all(|c| c.is_ascii_digit()) || !fp.bytes().all(|c| c.is_ascii_digit()) { return None; }
    if m.contains('.') && fp.is_empty() { return None; }
    let num = Integer::from_str(&format!("{ip}{fp}")).ok()?;
    let r = &Q::from(num) * &p10(-(fp.len() as i64));
    Some(if s.starts_with('-') { -r } else { r })
}

// ------------------------------------------------------------------ precision level: constants, Gamma
struct Lv { name: &'static str, w: i64, n: usize, s: Q, em: Option<Iv>, cache: BTreeMap<String, Iv>, pi: Option<Iv> }
impl Lv {
    /// T = s^10 is the incomplete-Gamma split point; s > 1 is required (hard guard)
    fn new(name: &'static str, w: i64, n: usize, s: Q) -> R<Lv> {
        if !(60..=WCAP).contains(&w) || !(8..=NCAP).contains(&n) { return Err("precision request outside caps".into()); }
        if !(s > ri(1)) { return Err("Gamma split base s must exceed 1".into()); }
        if !(s.numerator_ref().to_string().len() <= 4 && s.denominator_ref().to_string().len() <= 4) { return Err("Gamma split base outside caps".into()); }
        Ok(Lv { name, w, n, s, em: None, cache: BTreeMap::new(), pi: None })
    }
    fn t(&self) -> Q { self.s.pow(10) }
    /// e^-T: e^T by Taylor with geometric tail t_K/(1-T/(K+1)), K > 2T; reciprocal outward
    fn exp_minus_t(&mut self) -> R<Iv> {
        if let Some(e) = &self.em { return Ok(e.clone()); }
        let (t, w) = (self.t(), self.w);
        let thr = p10(-w + 2);
        let mut term = Iv::ex(ri(1));
        let mut sum = Iv::ex(ri(0));
        for k in 0..KCAP {
            if ri(k as i64) > &t * &ri(2) && term.hi <= thr {
                let rho = &t / &ri(k as i64 + 1);
                if rho >= ri(1) { return Err("exp tail ratio >= 1".into()); }
                let tail = &term.hi / &(&ri(1) - &rho);
                let e = Iv { lo: sum.lo.clone(), hi: &sum.hi + &tail };
                let em = e.recip()?.snap(w);
                self.em = Some(em.clone());
                return Ok(em);
            }
            sum = sum.add(&term).snap(w);
            term = term.scale(&(&t / &ri(k as i64 + 1))).snap(w);
        }
        Err("exp loop cap".into())
    }
    /// Gamma(x), 0 < x <= 3, 10x integer, T = s^10 (T^x exact), T > x - 1 required (hard guard):
    ///   Gamma(x) = T^x e^-T sum_k T^k/(x)_(k+1) + Gamma(x,T),  0 <= Gamma(x,T) <= T^(x-1) e^-T max(1, T/(T-x+1))
    fn gamma_base(&mut self, x: &Q) -> R<Iv> {
        if !(*x > ri(0) && *x <= ri(3)) { return Err("gamma_base argument outside (0,3]".into()); }
        let e10 = toi(&(x * &ri(10))).map_err(|_| "Gamma argument denominator must divide 10".to_string())?;
        let (t, w) = (self.t(), self.w);
        if !(t > x - &ri(1)) { return Err("upper incomplete Gamma bound needs T > x-1".into()); }
        let em = self.exp_minus_t()?;
        let thr = p10(-w + 2);
        let mut term = Iv::ex(x.inv());
        let mut sum = Iv::ex(ri(0));
        let mut ser = None;
        for k in 0..KCAP {
            if ri(k as i64) > &t * &ri(2) && term.hi <= thr {
                let rho = &t / &(x + &ri(k as i64 + 1));
                if rho >= ri(1) { return Err("gamma tail ratio >= 1".into()); }
                ser = Some(Iv { lo: sum.lo.clone(), hi: &sum.hi + &(&term.hi / &(&ri(1) - &rho)) });
                break;
            }
            sum = sum.add(&term).snap(w);
            term = term.scale(&(&t / &(x + &ri(k as i64 + 1)))).snap(w);
        }
        let ser = ser.ok_or("gamma loop cap")?;
        let low = ser.scale(&self.s.pow(e10 as u64)).mul(&em).snap(w);
        let fac = if *x <= ri(1) { ri(1) } else { &t / &(&(&t - x) + &ri(1)) };
        let ub = &(&qpow(&self.s, e10 - 10) * &em.hi) * &fac;
        Ok(Iv { lo: low.lo, hi: &low.hi + &ub }.snap(w))
    }
    /// Gamma at any rational with denominator | 10: exact factorial at positive integers, pole refusal,
    /// exact recurrence into (0,1] and gamma_base there
    fn gamma(&mut self, x: &Q) -> R<Iv> {
        let key = qstr(x);
        if let Some(v) = self.cache.get(&key) { return Ok(v.clone()); }
        let g = if x.is_integer() {
            let n = toi(x)?;
            if n <= 0 { return Err("Gamma pole".into()); }
            Iv::ex(fact(n - 1)?)
        } else {
            let mut y = x.clone();
            let mut f = ri(1);
            for _ in 0..1000 { if y > ri(1) { y = &y - &ri(1); f = &f * &y; } else { break; } }
            for _ in 0..1000 { if y <= ri(0) { f = &f / &y; y = &y + &ri(1); } else { break; } }
            if !(y > ri(0) && y <= ri(1)) { return Err("Gamma reduction cap".into()); }
            self.gamma_base(&y)?.scale(&f).snap(self.w)
        };
        self.cache.insert(key, g.clone());
        Ok(g)
    }
    /// pi (controls only): Machin formula
    fn pi(&mut self) -> R<Iv> {
        if let Some(p) = &self.pi { return Ok(p.clone()); }
        let p = atan_inv(5, self.w)?.scale(&ri(16)).sub(&atan_inv(239, self.w)?.scale(&ri(4))).snap(self.w);
        self.pi = Some(p.clone());
        Ok(p)
    }
}
/// arctan(1/m): alternating decreasing series, value between consecutive partial sums
fn atan_inv(m: i64, w: i64) -> R<Iv> {
    let mq = ri(m);
    let m2 = &mq * &mq;
    let mut pw = mq.clone();
    let mut s = ri(0);
    let thr = p10(-(w + 5));
    for k in 0..KCAP {
        let term = (&ri(2 * k as i64 + 1) * &pw).inv();
        let s2 = if k % 2 == 0 { &s + &term } else { &s - &term };
        if term < thr { return Ok(Iv { lo: qmin(s.clone(), s2.clone()), hi: qmax(s, s2) }); }
        s = s2;
        pw = &pw * &m2;
    }
    Err("arctan loop cap".into())
}
/// outward n-th root of a positive interval on the 10^-w grid (Integer::root verified exactly; controls only)
fn root_iv(iv: &Iv, n: u32, w: i64) -> R<Iv> {
    if !(iv.lo > ri(0)) || !(1..=10).contains(&n) { return Err("root of non-positive interval or bad order".into()); }
    let sc = p10(n as i64 * w);
    let a = floor_q(&(&iv.lo * &sc));
    let mut y = a.root(n);
    for _ in 0..4 { if y.pow(n as u64) > a { y = &y - &Integer::from(1); } }
    for _ in 0..4 { if (&y + &Integer::from(1)).pow(n as u64) <= a { y = &y + &Integer::from(1); } }
    if !(y.pow(n as u64) <= a && (&y + &Integer::from(1)).pow(n as u64) > a) { return Err("root lower check".into()); }
    let b = ceil_q(&(&iv.hi * &sc));
    let mut z = b.root(n);
    for _ in 0..4 { if z.pow(n as u64) < b { z = &z + &Integer::from(1); } }
    if !(z.pow(n as u64) >= b) { return Err("root upper check".into()); }
    let d = p10(w);
    Ok(Iv { lo: &Q::from(y) / &d, hi: &Q::from(z) / &d })
}

// ------------------------------------------------------------------ hypergeometric-type series, exact
struct Ser { part: Q, tail: Q }
impl Ser { fn iv(&self, w: i64) -> Iv { Iv { lo: &self.part - &self.tail, hi: &self.part + &self.tail }.snap(w) } }
/// sum_k t_k, t_{k+1} = t_k prod_i (num_i + k)/(den_i.0 + den_i.1 k). Partial sum k < n exact;
/// |tail| <= |t_n|/(1-R), R = prod_i max(f_i(n), 1/den_i.1) (each f_i monotone, positive for k >= n)
fn hyp_series(t0: Q, num: &[Q; 4], den: &[(Q, i64); 4], n: usize) -> R<Ser> {
    if !(8..=NCAP).contains(&n) { return Err("series length outside caps".into()); }
    let mut t = t0;
    let mut part = ri(0);
    for k in 0..n {
        part = &part + &t;
        let kq = ri(k as i64);
        let mut r = ri(1);
        for i in 0..4 {
            let dq = &den[i].0 + &(&kq * &ri(den[i].1));
            if dq.is_zero() { return Err("series denominator zero".into()); }
            r = &r * &(&(&num[i] + &kq) / &dq);
        }
        t = &t * &r;
    }
    let nq = ri(n as i64);
    let mut big = ri(1);
    for i in 0..4 {
        if !(1..=2).contains(&den[i].1) { return Err("series slope".into()); }
        let p = &num[i] + &nq;
        let q = &den[i].0 + &(&nq * &ri(den[i].1));
        if !(p > ri(0) && q > ri(0)) { return Err("tail factors not positive at N".into()); }
        big = &big * &qmax(&p / &q, rq(1, den[i].1));
    }
    if big >= ri(1) { return Err("tail ratio bound >= 1".into()); }
    Ok(Ser { part, tail: &t.abs() / &(&ri(1) - &big) })
}

// ------------------------------------------------------------------ integrals
#[derive(Clone, Copy, PartialEq, Debug)]
enum Mut { None, FlipTerm2, DropGammaSD, WrongG1Gamma }
/// Euclidean equal-unit-mass two-loop vacuum sunset E(nu1,nu2,nu3) in D dims (measure d^Dk/pi^(D/2)).
/// Domain (all guarded): integer powers 1..6, 0 < D < 4, nu1+nu2-D/2 > 0, nu1+nu3-D/2 > 0, nu1-D/2 not an
/// integer, and every Gamma argument a rational with denominator dividing 10 away from poles.
fn sunset_e(lv: &mut Lv, nu: [i64; 3], d: &Q, mt: Mut) -> R<Iv> {
    if nu.iter().any(|&v| !(1..=6).contains(&v)) { return Err("sunset powers must be 1..6 (power 0: use the tadpole product)".into()); }
    if !(*d > ri(0) && *d < ri(4)) { return Err("D outside (0,4)".into()); }
    let w = lv.w;
    let h = d / &ri(2);
    let (n1, n2, n3) = (ri(nu[0]), ri(nu[1]), ri(nu[2]));
    let n23 = &n2 + &n3;
    let s = &n1 + &n23;
    let a2 = &(&n1 + &n2) - &h;
    let a3 = &(&n1 + &n3) - &h;
    let beta = &a2 + &a3;
    if !(a2 > ri(0) && a3 > ri(0)) { return Err("z^(nu1-h) branch: x-integral diverges".into()); }
    if (&n1 - &h).is_integer() { return Err("nu1-h integer: connection formula degenerate".into()); }
    let f1 = fact(nu[0] - 1)?;
    let f2 = fact(nu[1] - 1)?;
    let f3 = fact(nu[2] - 1)?;
    let f23 = fact(nu[1] + nu[2] - 1)?;
    // term 1
    let ga = lv.gamma(&(&n23 - &h))?;
    let gb = if mt == Mut::WrongG1Gamma { lv.gamma(&(&(&n1 - &h) + &ri(1)))? } else { lv.gamma(&(&n1 - &h))? };
    let g1 = ga.mul(&gb).scale(&(&(&f1 * &f2) * &f3).inv()).snap(w);
    let u = hyp_series(&(&f2 * &f3) / &f23, &[&n23 - &h, h.clone(), n2.clone(), n3.clone()],
        &[(&(&ri(1) + &h) - &n1, 1), (ri(1), 1), (n23.clone(), 2), (&n23 + &ri(1), 2)], lv.n)?;
    // term 2
    let gsd = if mt == Mut::DropGammaSD { Iv::ex(ri(1)) } else { lv.gamma(&(&s - d))? };
    let num2 = gsd.mul(&lv.gamma(&(&h - &n1))?).mul(&lv.gamma(&a2)?).mul(&lv.gamma(&a3)?);
    let den2 = lv.gamma(&h)?.mul(&lv.gamma(&beta)?).scale(&(&f2 * &f3));
    let g2 = num2.div(&den2)?.snap(w);
    let v = hyp_series(ri(1), &[n1.clone(), &s - d, a2.clone(), a3.clone()],
        &[(&(&ri(1) + &n1) - &h, 1), (ri(1), 1), (beta.clone(), 2), (&beta + &ri(1), 2)], lv.n)?;
    let t1 = g1.mul(&u.iv(w));
    let mut t2 = g2.mul(&v.iv(w));
    if mt == Mut::FlipTerm2 { t2 = t2.neg(); }
    Ok(t1.add(&t2).snap(w))
}
/// Wick rotation sign: each Minkowski propagator 1/(k^2-m^2+i0)^nu -> (-1)^nu / (kE^2+m^2)^nu
fn sign_m(total_power: i64) -> Q { if total_power % 2 == 0 { ri(1) } else { ri(-1) } }
fn sunset_m(lv: &mut Lv, nu: [i64; 3], d: &Q, mt: Mut) -> R<Iv> { Ok(sunset_e(lv, nu, d, mt)?.scale(&sign_m(nu[0] + nu[1] + nu[2]))) }
/// Minkowski one-loop tadpole (-1)^a Gamma(a-h)/Gamma(a), m = 1; domain: a in 1..6, 0 < D < 4
fn tadpole_m(lv: &mut Lv, a: i64, d: &Q) -> R<Iv> {
    if !(1..=6).contains(&a) || !(*d > ri(0) && *d < ri(4)) { return Err("tadpole input outside limits".into()); }
    let h = d / &ri(2);
    Ok(lv.gamma(&(&ri(a) - &h))?.scale(&(&sign_m(a) / &fact(a - 1)?)).snap(lv.w))
}

// ------------------------------------------------------------------ one precision level
struct Run { vals: BTreeMap<String, Iv>, checks: BTreeMap<String, bool> }
fn dpt() -> Q { &ri(4) - &(&rq(EPS.0, EPS.1) * &ri(2)) }
const VKEYS: [(&str, [i64; 3]); 4] = [("vacuum_111", [1, 1, 1]), ("vacuum_211", [2, 1, 1]), ("vacuum_121", [1, 2, 1]), ("vacuum_112", [1, 1, 2])];
fn run_level(lv: &mut Lv) -> R<Run> {
    let d = dpt();
    let mut vals = BTreeMap::new();
    let t1 = tadpole_m(lv, 1, &d)?;
    vals.insert("vacuum_110".to_string(), t1.mul(&t1).snap(lv.w));
    vals.insert("tadpole_1".to_string(), t1);
    for (k, nu) in VKEYS { vals.insert(k.to_string(), sunset_m(lv, nu, &d, Mut::None)?); }
    let mut ck = BTreeMap::new();
    let v = |k: &str| vals[k].clone();
    // C1 permutation (non-trivial: 211 uses the nu1=2 branch, 121/112 the nu1=1 branch)
    ck.insert("C1_perm_211_121".into(), v("vacuum_211").meets(&v("vacuum_121")));
    ck.insert("C1_perm_121_112".into(), v("vacuum_121").meets(&v("vacuum_112")));
    ck.insert("C1_perm_211_112".into(), v("vacuum_211").meets(&v("vacuum_112")));
    // C2 dot + mass homogeneity: M(211) = (D-3)/3 M(111)
    let fdot = &(&d - &ri(3)) / &ri(3);
    ck.insert("C2_dot_homogeneity".into(), v("vacuum_211").meets(&v("vacuum_111").scale(&fdot)));
    // C3 D = 1 closed forms from x-space: E(111) = pi/3, E(211) = E(121) = 2 pi/9
    let one = ri(1);
    let pi = lv.pi()?;
    let e111 = sunset_e(lv, [1, 1, 1], &one, Mut::None)?;
    ck.insert("C3_D1_111".into(), e111.meets(&pi.scale(&rq(1, 3))));
    ck.insert("C3_D1_211".into(), sunset_e(lv, [2, 1, 1], &one, Mut::None)?.meets(&pi.scale(&rq(2, 9))));
    ck.insert("C3_D1_121".into(), sunset_e(lv, [1, 2, 1], &one, Mut::None)?.meets(&pi.scale(&rq(2, 9))));
    ck.insert("C3_D1_width_ok".into(), rel_digits(&e111.lo, &e111.hi) >= 65);
    // C4 Gamma identities
    let w = lv.w;
    let g = |lv: &mut Lv, n: i64, dd: i64| lv.gamma(&rq(n, dd));
    let gh = g(lv, 1, 2)?;
    ck.insert("C4_gamma_half_sq_pi".into(), gh.mul(&gh).meets(&pi));
    let s5 = root_iv(&Iv::ex(ri(5)), 2, w)?;
    ck.insert("C4_reflection_1_10".into(), g(lv, 1, 10)?.mul(&g(lv, 9, 10)?).meets(&pi.mul(&s5.add(&Iv::ex(ri(1))))));
    let spi = root_iv(&pi, 2, w)?;
    let two45 = root_iv(&Iv::ex(ri(16)), 5, w)?;
    ck.insert("C4_duplication_1_10".into(), g(lv, 1, 10)?.mul(&g(lv, 3, 5)?).meets(&two45.mul(&spi).mul(&g(lv, 1, 5)?)));
    ck.insert("C4_direct_11_10".into(), lv.gamma_base(&rq(11, 10))?.meets(&g(lv, 1, 10)?.scale(&rq(1, 10))));
    ck.insert("C4_direct_27_10".into(), lv.gamma_base(&rq(27, 10))?.meets(&g(lv, 7, 10)?.scale(&rq(119, 100))));
    // C5 signs fixed by the derivation: T(1) = -Gamma(-9/10) > 0, every M > 0 at D = 19/5
    ck.insert("C5_signs_positive".into(), vals.values().all(|x| x.lo > ri(0)));
    for (k, x) in vals.iter() { ck.insert(format!("width_ge65_{k}"), rel_digits(&x.lo, &x.hi) >= 65); }
    Ok(Run { vals, checks: ck })
}

/// serialization falsifiers for one signed enclosure: outward direction, refusals, acceptance
fn ser_controls(tag: &str, x: &Iv, out: &mut BTreeMap<String, bool>) -> R<()> {
    let lo = dec_dir(&x.lo, false, SIG)?;
    let hi = dec_dir(&x.hi, true, SIG)?;
    let (l, h) = (plain_dec(&lo).ok_or("lo parse")?, plain_dec(&hi).ok_or("hi parse")?);
    out.insert(format!("S_{tag}_outward"), l <= x.lo && x.hi <= h);
    out.insert(format!("S_{tag}_correct_accepted"), entry_check(&lo, &hi, x).is_ok());
    out.insert(format!("S_{tag}_reversed_refused"), entry_check(&hi, &lo, x).is_err());
    let mid = &(&x.lo + &x.hi) / &ri(2);
    let raised_lo = dec_dir(&mid, true, SIG + 100)?; // strictly above the internal lower bound
    let lowered_hi = dec_dir(&mid, false, SIG + 100)?; // strictly below the internal upper bound
    out.insert(format!("S_{tag}_raised_lo_refused"), entry_check(&raised_lo, &hi, x).is_err());
    out.insert(format!("S_{tag}_lowered_hi_refused"), entry_check(&lo, &lowered_hi, x).is_err());
    Ok(())
}

/// mutation sensitivity: every mutation must make its targeted check FAIL; input limits must be refused
fn mutations(lv: &mut Lv, base: &Run) -> R<BTreeMap<String, bool>> {
    let d = dpt();
    let mut out = BTreeMap::new();
    let fdot = &(&d - &ri(3)) / &ri(3);
    for (name, mt) in [("FlipTerm2", Mut::FlipTerm2), ("DropGammaSD", Mut::DropGammaSD), ("WrongG1Gamma", Mut::WrongG1Gamma)] {
        let m111 = sunset_m(lv, [1, 1, 1], &d, mt)?;
        let m211 = sunset_m(lv, [2, 1, 1], &d, mt)?;
        let m121 = sunset_m(lv, [1, 2, 1], &d, mt)?;
        let c1 = m211.meets(&m121);
        let c2 = m211.meets(&m111.scale(&fdot));
        out.insert(format!("M_{name}_detected"), !(c1 && c2));
    }
    let v = |k: &str| base.vals[k].clone();
    // power falsifiers
    let wrong_exp = &(&ri(3) - &d) / &ri(3); // (S-D)/3 instead of (D-S)/3
    out.insert("M_WrongMassExponent_detected".into(), !v("vacuum_211").meets(&v("vacuum_111").scale(&wrong_exp)));
    out.insert("M_Power211As111_detected".into(), !v("vacuum_111").meets(&v("vacuum_111").scale(&fdot)));
    let t2 = tadpole_m(lv, 2, &d)?;
    out.insert("M_TadpolePower2As1_detected".into(), !t2.mul(&t2).meets(&v("vacuum_110")));
    // sign falsifiers
    let e111 = v("vacuum_111").neg(); // Euclidean value used as if Minkowski
    out.insert("M_EuclidSignAsMinkowski_detected".into(), !v("vacuum_211").meets(&e111.scale(&fdot)));
    let wrong_t = v("tadpole_1").neg(); // tadpole without (-1)^a
    out.insert("M_TadpoleSign_detected".into(), !(wrong_t.lo > ri(0)));
    out.insert("M_Sunset111SignFlip_detected".into(), !v("vacuum_111").neg().meets(&v("vacuum_111")));
    // input limits / branches / guards (each must be refused with Err)
    let mut small = Lv::new("guard", 80, 20, rq(21, 20))?; // T = (21/20)^10 < 1.63
    let refusals: Vec<(&str, bool)> = vec![
        ("R_D_eq_4", sunset_e(lv, [1, 1, 1], &ri(4), Mut::None).is_err()),
        ("R_D_21_5", sunset_e(lv, [1, 1, 1], &rq(21, 5), Mut::None).is_err()),
        ("R_D_eq_0", sunset_e(lv, [1, 1, 1], &ri(0), Mut::None).is_err()),
        ("R_power0_110", sunset_e(lv, [1, 1, 0], &d, Mut::None).is_err()),
        ("R_power7", sunset_e(lv, [7, 1, 1], &d, Mut::None).is_err()),
        ("R_tadpole_power0", tadpole_m(lv, 0, &d).is_err()),
        ("R_gamma_denominator_3", lv.gamma(&rq(1, 3)).is_err()),
        ("R_gamma_pole", lv.gamma(&ri(-2)).is_err()),
        ("R_precision_cap", Lv::new("x", WCAP + 1, 100, rq(7, 4)).is_err()),
        ("R_split_base_s_eq_1", Lv::new("x", 100, 100, ri(1)).is_err()),
        ("R_split_base_s_lt_1", Lv::new("x", 100, 100, rq(1, 2)).is_err()),
        ("R_split_T_le_x_minus_1", small.gamma_base(&rq(27, 10)).is_err()),
        ("R_series_cap", hyp_series(ri(1), &[ri(1), ri(1), ri(1), ri(1)], &[(ri(1), 1), (ri(1), 1), (ri(1), 2), (ri(1), 2)], NCAP + 1).is_err()),
        ("R_series_divergent_ratio", hyp_series(ri(1), &[ri(1), ri(1), ri(1), ri(1)], &[(ri(1), 1), (ri(1), 1), (ri(1), 1), (ri(1), 1)], 50).is_err()),
    ];
    for (k, b) in refusals { out.insert(k.to_string(), b); }
    // serialization falsifiers on positive and negative enclosures
    ser_controls("pos_vacuum_111", &v("vacuum_111"), &mut out)?;
    ser_controls("neg_euclid_111", &e111, &mut out)?;
    let gneg = lv.gamma(&rq(-9, 10))?;
    out.insert("S_neg_gamma_m9_10_is_negative".into(), gneg.hi < ri(0));
    ser_controls("neg_gamma_m9_10", &gneg, &mut out)?;
    // sign mirror: the outward lower bound of -x is minus the outward upper bound of x
    let x = v("vacuum_111");
    out.insert("S_sign_mirror".into(), dec_dir(&e111.lo, false, SIG)? == format!("-{}", dec_dir(&x.hi, true, SIG)?)
        && dec_dir(&e111.hi, true, SIG)? == format!("-{}", dec_dir(&x.lo, false, SIG)?));
    out.insert("S_malformed_refused".into(), ["1.2.3", "1.", " 1", "1e5", "+1", "--1", ".5", "", "1,0"].iter().all(|s| plain_dec(s).is_none()));
    Ok(out)
}
/// read-back of one emitted pair: exact parse, lo <= hi, internal interval contained
fn entry_check(lo: &str, hi: &str, internal: &Iv) -> R<i64> {
    let l = plain_dec(lo).ok_or("malformed lo")?;
    let h = plain_dec(hi).ok_or("malformed hi")?;
    if !(l <= h) { return Err("bound reversal".into()); }
    if !internal.within(&Iv { lo: l.clone(), hi: h.clone() }) { return Err("emitted bounds do not contain the internal enclosure".into()); }
    Ok(rel_digits(&l, &h))
}
fn emit(x: &Iv) -> R<(Value, i64)> {
    let lo = dec_dir(&x.lo, false, SIG)?;
    let hi = dec_dir(&x.hi, true, SIG)?;
    let dg = entry_check(&lo, &hi, x)?;
    Ok((json!({"lo": lo, "hi": hi, "reliable_significant_digits": dg, "im": "0"}), dg))
}

// ------------------------------------------------------------------ documents
fn convention() -> Value {
    json!({
        "metric": "(+,-,-,-)",
        "measure_per_loop": "d^D k / (i*pi^(D/2))",
        "propagator": "1/(q^2 - m^2 + i0)^nu (massive), 1/(q^2 + i0)^nu (massless)",
        "mass_squared": "1",
        "normalization": "none: no exp(gamma_E*eps), no Gamma(1+eps) or mu factors",
        "sheet": "principal (+i0); all values below are real, imaginary part exactly 0",
        "epsilon_role": "D = 4 - 2*epsilon; values are at exact fixed epsilon, not Laurent coefficients"
    })
}
fn levels_meta(l1: &Lv, l2: &Lv) -> Value {
    let f = |l: &Lv| json!({"name": l.name, "fixed_point_digits": l.w, "series_terms": l.n, "gamma_T": format!("({})^10", qstr(&l.s))});
    json!([f(l1), f(l2)])
}
fn render(v: &Value) -> R<String> {
    let mut s = serde_json::to_string_pretty(v).map_err(|e| e.to_string())?;
    s.push('\n');
    if !s.is_ascii() || s.len() > FCAP { return Err("output not ASCII or too large".into()); }
    Ok(s)
}
fn write_new(path: &str, s: &str) -> R<Vec<u8>> {
    let mut f = std::fs::OpenOptions::new().write(true).create_new(true).mode(0o644).open(path).map_err(|e| format!("create_new failed: {}", e.kind()))?;
    f.write_all(s.as_bytes()).map_err(|e| e.to_string())?;
    f.sync_all().map_err(|e| e.to_string())?;
    drop(f);
    let back = std::fs::read(path).map_err(|e| e.to_string())?;
    if back != s.as_bytes() { return Err("read-back bytes differ".into()); }
    Ok(back)
}
fn vac_doc(r: &Run, l1: &Lv, l2: &Lv) -> R<Value> {
    let defs: BTreeMap<&str, (&str, i64, Vec<i64>)> = [
        ("tadpole_1", ("int d^Dk/(i*pi^(D/2)) 1/(k^2-m^2+i0)^a1", 1, vec![1])),
        ("vacuum_110", ("sunset family with a3 = 0: product of two tadpole_1", 2, vec![1, 1, 0])),
        ("vacuum_111", ("int int d^Dk d^Dl/(i*pi^(D/2))^2 1/[(k^2-m^2+i0)^a1 (l^2-m^2+i0)^a2 ((k+l)^2-m^2+i0)^a3]", 2, vec![1, 1, 1])),
        ("vacuum_211", ("same family, powers a1,a2,a3", 2, vec![2, 1, 1])),
        ("vacuum_121", ("same family, powers a1,a2,a3", 2, vec![1, 2, 1])),
        ("vacuum_112", ("same family, powers a1,a2,a3", 2, vec![1, 1, 2])),
    ].into_iter().collect();
    let mut ints = serde_json::Map::new();
    for (k, x) in &r.vals {
        let (def, loops, pw) = &defs[k.as_str()];
        let (val, _) = emit(x)?;
        let lines = if *loops == 1 { json!(["k"]) } else { json!(["k", "l", "k+l"]) };
        let masses = if *loops == 1 { json!(["1"]) } else { json!(["1", "1", "1"]) };
        ints.insert(k.clone(), json!({
            "definition": def, "loops": loops,
            "powers": {"type": "integer propagator exponents", "line_order": lines, "values": pw},
            "masses_squared": masses,
            "value": val
        }));
    }
    Ok(json!({
        "schema": SCHEMA_V,
        "content": "stand-alone equal-unit-mass two-loop vacuum seeds (and the one-loop tadpole); no other integrals",
        "epsilon": "1/10", "D": "19/5", "D_rule": "D = 4 - 2*epsilon",
        "convention": convention(),
        "integrals": ints,
        "bounds_rule": "lo <= value <= hi; lo/hi are exact finite decimals (rationals), outward-rounded to 90 significant digits from a rigorous exact-rational enclosure; reliable_significant_digits = largest d with hi-lo <= 10^-d min(|lo|,|hi|)",
        "method": "Euclidean rotation with sign (-1)^(a1+a2+a3); Feynman bubble + radial Euler integral; 2F1 connection 1-z -> z; termwise Beta integration -> two hypergeometric series at ratio 1/4 with exact rational partial sums and exact geometric tail bounds; Gamma at rational arguments by incomplete-Gamma split with exact tail bounds; outward rational intervals",
        "reported_level": "L2",
        "levels": levels_meta(l1, l2)
    }))
}

// ------------------------------------------------------------------ strict reading
/// outside strings only structure, whitespace, digits and '-' may occur: no floats, exponents, literals
fn prescan(b: &[u8]) -> R<()> {
    let mut ins = false;
    for &c in b {
        if ins { if c == b'"' { ins = false; } else if c < 0x20 { return Err("control byte in string".into()); } continue; }
        match c {
            b'"' => ins = true,
            b'{' | b'}' | b'[' | b']' | b',' | b':' | b' ' | b'\n' | b'-' | b'0'..=b'9' => {}
            _ => return Err("disallowed token outside strings (non-integer number, literal or stray byte)".into()),
        }
    }
    if ins { return Err("unterminated string".into()); }
    Ok(())
}
/// raw-text duplicate-key scan of syntactically valid JSON without backslashes
fn duplicate_key(b: &[u8]) -> Option<String> {
    enum F { O(BTreeSet<Vec<u8>>, bool), A }
    let mut st: Vec<F> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'{' => st.push(F::O(BTreeSet::new(), true)),
            b'[' => st.push(F::A),
            b'}' | b']' => { st.pop(); }
            b',' => { if let Some(F::O(_, ek)) = st.last_mut() { *ek = true; } }
            b'"' => {
                let j = i + 1 + b[i + 1..].iter().position(|&c| c == b'"')?;
                if let Some(F::O(keys, ek)) = st.last_mut() {
                    if *ek {
                        let k = b[i + 1..j].to_vec();
                        if !keys.insert(k.clone()) { return Some(String::from_utf8_lossy(&k).into_owned()); }
                        *ek = false;
                    }
                }
                i = j;
            }
            _ => {}
        }
        i += 1;
    }
    None
}
/// exact structural comparison; leaves under integrals.*.value.{lo,hi,reliable_significant_digits} are
/// checked separately (containment), everything else must be equal (keys, types, strings, integers)
fn cmp(path: &str, got: &Value, exp: &Value) -> R<()> {
    let skip = path.starts_with("integrals.") && (path.ends_with(".value.lo") || path.ends_with(".value.hi") || path.ends_with(".value.reliable_significant_digits"));
    match (got, exp) {
        (Value::Object(g), Value::Object(e)) => {
            for k in e.keys() { if !g.contains_key(k) { return Err(format!("missing key {path}/{k}")); } }
            for k in g.keys() { if !e.contains_key(k) { return Err(format!("extra key {path}/{k}")); } }
            for (k, ev) in e { cmp(&if path.is_empty() { k.clone() } else { format!("{path}.{k}") }, &g[k], ev)?; }
            Ok(())
        }
        (Value::Array(g), Value::Array(e)) => {
            if g.len() != e.len() { return Err(format!("array length differs at {path}")); }
            for (i, (gv, ev)) in g.iter().zip(e).enumerate() { cmp(&format!("{path}[{i}]"), gv, ev)?; }
            Ok(())
        }
        _ if skip => Ok(()),
        _ => if got == exp { Ok(()) } else { Err(format!("field differs at {path}")) },
    }
}

fn levels() -> R<(Lv, Lv)> { Ok((Lv::new("L1", 260, 220, rq(7, 4))?, Lv::new("L2", 360, 300, rq(9, 5))?)) }

fn solve(vpath: &str, apath: &str) -> R<bool> {
    let (mut l1, mut l2) = levels()?;
    let r1 = run_level(&mut l1)?;
    let r2 = run_level(&mut l2)?;
    let mut checks = BTreeMap::new();
    for (k, b) in &r1.checks { checks.insert(format!("L1_{k}"), *b); }
    for (k, b) in &r2.checks { checks.insert(format!("L2_{k}"), *b); }
    for k in r1.vals.keys() { checks.insert(format!("C6_levels_meet_{k}"), r1.vals[k].meets(&r2.vals[k])); }
    let muts = mutations(&mut l1, &r1)?;
    for (k, b) in &muts { checks.insert(format!("C7_{k}"), *b); }
    let vdoc = render(&vac_doc(&r2, &l1, &l2)?)?;
    let vb = write_new(vpath, &vdoc)?;
    let rb = verify_bytes(&vb, &r1, &r2, &l1, &l2);
    checks.insert("C8_readback_strict_vacuum".into(), rb.is_ok());
    let failed: Vec<String> = checks.iter().filter(|(_, b)| !**b).map(|(k, _)| k.clone()).collect();
    let mut digits = BTreeMap::new();
    for (k, x) in &r2.vals {
        let (l, h) = (plain_dec(&dec_dir(&x.lo, false, SIG)?).ok_or("lo")?, plain_dec(&dec_dir(&x.hi, true, SIG)?).ok_or("hi")?);
        digits.insert(k.clone(), rel_digits(&l, &h));
    }
    let audit = json!({
        "schema": SCHEMA_A,
        "failed_checks": failed,
        "checks": checks,
        "emitted_reliable_digits": digits,
        "internal_digits_L1": r1.vals.iter().map(|(k, x)| (k.clone(), rel_digits(&x.lo, &x.hi))).collect::<BTreeMap<_, _>>(),
        "internal_digits_L2": r2.vals.iter().map(|(k, x)| (k.clone(), rel_digits(&x.lo, &x.hi))).collect::<BTreeMap<_, _>>(),
        "levels": levels_meta(&l1, &l2),
        "note": "booleans and digit counts only; values are in the vacuum file"
    });
    write_new(apath, &render(&audit)?)?;
    if let Err(e) = rb { eprintln!("readback: {e}"); }
    Ok(failed.is_empty())
}

/// strict check of document bytes against independently recomputed levels
fn verify_bytes(b: &[u8], r1: &Run, r2: &Run, l1: &Lv, l2: &Lv) -> R<()> {
    if b.is_empty() || b.len() > FCAP { return Err("empty or oversized file".into()); }
    if !b.is_ascii() { return Err("non-ASCII bytes".into()); }
    if b.contains(&b'\\') { return Err("escape sequences are not allowed".into()); }
    prescan(b)?;
    let got: Value = serde_json::from_slice(b).map_err(|e| format!("not valid JSON: {:?} at line {}", e.classify(), e.line()))?;
    if let Some(k) = duplicate_key(b) { return Err(format!("duplicate key {k}")); }
    let exp_doc = vac_doc(r2, l1, l2)?;
    cmp("", &got, &exp_doc)?;
    for (k, iv) in &r2.vals {
        let e = &got["integrals"][k]["value"];
        let (lo, hi) = (e["lo"].as_str().ok_or(format!("{k}: lo not a string"))?, e["hi"].as_str().ok_or(format!("{k}: hi not a string"))?);
        let dg = entry_check(lo, hi, iv).map_err(|m| format!("{k}: {m}"))?;
        if e["reliable_significant_digits"].as_i64() != Some(dg) { return Err(format!("{k}: reliable_significant_digits mismatch")); }
        if dg < 65 { return Err(format!("{k}: fewer than 65 reliable digits")); }
        let ev = Iv { lo: plain_dec(lo).ok_or("lo")?, hi: plain_dec(hi).ok_or("hi")? };
        if !ev.meets(&r1.vals[k]) { return Err(format!("{k}: does not meet the independent L1 enclosure")); }
    }
    if render(&exp_doc)?.as_bytes() != b { return Err("bytes differ from the regenerated document".into()); }
    Ok(())
}

fn verify(vpath: &str) -> R<bool> {
    let meta = std::fs::symlink_metadata(vpath).map_err(|_| "cannot stat file")?;
    if !meta.file_type().is_file() || meta.len() as usize > FCAP { eprintln!("verify: refused: not a regular file or oversized"); return Ok(false); }
    let b = std::fs::read(vpath).map_err(|_| "cannot read file")?;
    let (mut l1, mut l2) = levels()?;
    let r1 = run_level(&mut l1)?;
    let r2 = run_level(&mut l2)?;
    if let Some((k, _)) = r1.checks.iter().chain(r2.checks.iter()).find(|(_, v)| !**v) { eprintln!("verify: control failed: {k}"); return Ok(false); }
    match verify_bytes(&b, &r1, &r2, &l1, &l2) {
        Ok(()) => Ok(true),
        Err(e) => { eprintln!("verify: refused: {e}"); Ok(false) }
    }
}

fn main() {
    if std::env::var("SYMBOLICA_LICENSE").map(|v| v.is_empty()).unwrap_or(true) { std::process::exit(3); }
    if !symbolica::license::LicenseManager::is_licensed() { std::process::exit(3); }
    let a: Vec<String> = std::env::args().collect();
    let res = match (a.len(), a.get(1).map(|s| s.as_str())) {
        (4, Some("solve")) => {
            if a[2] == a[3] || std::path::Path::new(&a[2]).symlink_metadata().is_ok() || std::path::Path::new(&a[3]).symlink_metadata().is_ok() {
                eprintln!("output exists or paths equal; nothing written"); std::process::exit(2)
            }
            solve(&a[2], &a[3])
        }
        (3, Some("verify")) => verify(&a[2]),
        _ => { eprintln!("usage: emvs solve VACUUM.json AUDIT.json | emvs verify VACUUM.json"); std::process::exit(2) }
    };
    match res {
        Ok(true) => println!("pass=true"),
        Ok(false) => { println!("pass=false"); std::process::exit(1) }
        Err(e) => { eprintln!("FAIL: {e}"); std::process::exit(5) }
    }
}
