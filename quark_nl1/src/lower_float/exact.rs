//! Exact reduction of one-loop numerators to scalar integrals with unit powers.
//! Everything is a rational number; the regulator dependence is an exact Taylor series in eps
//! truncated after eps^(MO-1). All divisors are (a/2 - eps) with a a positive integer or Gram determinants,
//! so no coefficient ever has a pole.
use crate::real::R as Rational;
use std::collections::BTreeMap;

pub const MO: usize = 5; // eps^0 .. eps^4
pub type Q = Rational;
pub fn q(a: i64, b: i64) -> Q { Rational::from((a, b)) }
pub fn qi(a: i64) -> Q { Rational::from(a) }
/// truncated eps series with rational coefficients
#[derive(Clone, Debug, PartialEq)]
pub struct Es(pub [Q; MO]);
impl Es {
    pub fn zero() -> Self { Es(std::array::from_fn(|_| Q::zero())) }
    pub fn cst(x: Q) -> Self { let mut r = Self::zero(); r.0[0] = x; r }
    pub fn is_zero(&self) -> bool { self.0.iter().all(|x| x.is_zero()) }
    pub fn add(&mut self, o: &Es) { for i in 0..MO { if !o.0[i].is_zero() { self.0[i] += &o.0[i]; } } }
    pub fn scale(&self, k: &Q) -> Es { Es(std::array::from_fn(|i| if self.0[i].is_zero() { Q::zero() } else { &self.0[i] * k })) }
    pub fn mul(&self, o: &Es) -> Es { let mut r = Es::zero(); for i in 0..MO { if self.0[i].is_zero() { continue; } for j in 0..MO - i { if o.0[j].is_zero() { continue; } let t = &self.0[i] * &o.0[j]; r.0[i + j] += &t; } } r }
    /// divided by (a + b eps), a != 0
    pub fn divlin(&self, a: &Q, b: &Q) -> Es { assert!(!a.is_zero()); let mut r = Es::zero(); for i in 0..MO { let mut v = self.0[i].clone(); if i > 0 { let t = &r.0[i - 1] * b; v -= &t; } r.0[i] = &v / a; } r }
}

pub const NV: usize = 6;
pub type Mono = [u8; NV];
/// polynomial in up to NV variables with Es coefficients
#[derive(Clone, Debug, Default)]
pub struct Poly(pub BTreeMap<Mono, Es>);
impl Poly {
    pub fn add_term(&mut self, m: Mono, c: &Es) { if c.is_zero() { return; } let e = self.0.entry(m).or_insert_with(Es::zero); e.add(c); if e.is_zero() { self.0.remove(&m); } }
}
/// polynomial with plain rational coefficients
#[derive(Clone, Debug, Default)]
pub struct Rp(pub BTreeMap<Mono, Q>);
impl Rp {
    pub fn cst(x: Q) -> Self { let mut r = Rp::default(); r.add_term([0; NV], &x); r }
    pub fn var(i: usize) -> Self { let mut m = [0; NV]; m[i] = 1; let mut r = Rp::default(); r.add_term(m, &qi(1)); r }
    pub fn add_term(&mut self, m: Mono, c: &Q) { if c.is_zero() { return; } let e = self.0.entry(m).or_insert_with(Q::zero); *e += c; if e.is_zero() { self.0.remove(&m); } }
    pub fn add(mut self, o: &Rp) -> Self { for (m, c) in &o.0 { self.add_term(*m, c); } self }
    pub fn scale(&self, k: &Q) -> Rp { if k.is_zero() { return Rp::default(); } Rp(self.0.iter().map(|(m, c)| (*m, c * k)).collect()) }
    pub fn mul(&self, o: &Rp) -> Rp { let mut r = Rp::default(); for (a, x) in &self.0 { for (b, y) in &o.0 { let mut m = *a; for i in 0..NV { m[i] += b[i]; } r.add_term(m, &(x * y)); } } r }
    pub fn pow(&self, n: u8) -> Rp { let mut r = Rp::cst(qi(1)); for _ in 0..n { r = r.mul(self); } r }
}

pub fn inverse(a: &Vec<Vec<Q>>) -> Vec<Vec<Q>> {
    let n = a.len(); let mut m: Vec<Vec<Q>> = a.iter().enumerate().map(|(i, r)| { let mut r = r.clone(); for j in 0..n { r.push(qi((i == j) as i64)); } r }).collect();
    for c in 0..n {
        let p = (c..n).find(|&r| !m[r][c].is_zero()).expect("singular Gram matrix"); m.swap(c, p);
        let iv = m[c][c].inv(); for x in m[c].iter_mut() { *x = &*x * &iv; }
        for r in 0..n { if r == c || m[r][c].is_zero() { continue; } let f = m[r][c].clone(); for k in 0..2 * n { let t = &m[c][k] * &f; m[r][k] -= &t; } }
    }
    m.into_iter().map(|r| r[n..].to_vec()).collect()
}

/// Sum over complete pairings of prod (v_i.v_j) for vectors with multiplicities n
pub fn wick(n: &mut Vec<u8>, g: &Vec<Vec<Q>>) -> Q {
    let f = match n.iter().position(|&x| x > 0) { None => return qi(1), Some(f) => f };
    n[f] -= 1; let mut s = Q::zero();
    for j in f..n.len() { if n[j] == 0 || g[f][j].is_zero() { continue; } let mult = n[j] as i64; n[j] -= 1; let w = wick(n, g); n[j] += 1; let t = &(&w * &g[f][j]) * &qi(mult); s += &t; }
    n[f] += 1; s
}
