//! Clifford algebra over Q[kappa] in an orthogonal basis e_0..e_5 (four external directions, n along the extra-dimensional part of k,
//! t one representative of the directions transverse to everything). Blades are bit masks.
use crate::lower_float::exact::*;
use std::collections::BTreeMap;

#[derive(Clone, Debug, Default)]
pub struct Mv(pub BTreeMap<u8, Rp>);
pub struct Cl { pub sq: [Q; 6] }
impl Cl {
    /// e_a e_b = sign * product of squares * e_(a xor b)
    pub fn blade(&self, a: u8, b: u8) -> Q {
        let mut n = 0; let mut x = a >> 1; while x != 0 { n += (x & b).count_ones(); x >>= 1; }
        let mut r = qi(if n % 2 == 0 { 1 } else { -1 }); for i in 0..6 { if a & b & (1 << i) != 0 { r = &r * &self.sq[i]; } } r
    }
    pub fn mul(&self, a: &Mv, b: &Mv) -> Mv {
        let mut r: BTreeMap<u8, Rp> = BTreeMap::new();
        for (x, p) in &a.0 { for (y, q) in &b.0 { let s = self.blade(*x, *y); let t = p.mul(q).scale(&s); let e = r.entry(x ^ y).or_default(); *e = std::mem::take(e).add(&t); } }
        r.retain(|_, p| !p.0.is_empty()); Mv(r)
    }
    pub fn prod(&self, f: &[&Mv]) -> Mv { let mut r = f[0].clone(); for x in &f[1..] { r = self.mul(&r, x); } r }
    /// normalised trace, Tr 1 = 4, of a product
    pub fn tr2(&self, a: &Mv, b: &Mv) -> Rp { let mut r = Rp::default(); for (x, p) in &a.0 { if let Some(q) = b.0.get(x) { r = r.add(&p.mul(q).scale(&(&self.blade(*x, *x) * &qi(4)))); } } r }
    pub fn tr(&self, a: &Mv) -> Rp { a.0.get(&0).map(|p| p.scale(&qi(4))).unwrap_or_default() }
}
impl Mv {
    pub fn s(x: Q) -> Mv { let mut r = Mv::default(); if !x.is_zero() { r.0.insert(0, Rp::cst(x)); } r }
    pub fn e(a: usize) -> Mv { let mut r = Mv::default(); r.0.insert(1 << a, Rp::cst(qi(1))); r }
    pub fn add(mut self, o: &Mv) -> Mv { for (b, p) in &o.0 { let e = self.0.entry(*b).or_default(); *e = std::mem::take(e).add(p); } self.0.retain(|_, p| !p.0.is_empty()); self }
    pub fn scale(&self, k: &Q) -> Mv { let mut r = Mv(self.0.iter().map(|(b, p)| (*b, p.scale(k))).collect()); r.0.retain(|_, p| !p.0.is_empty()); r }
}
/// c k + v as a slashed vector: k = sum kappa_a e_a + kappa_4 n
pub fn slash(v: &[Q; 4], c: i64) -> Mv {
    let mut r = Mv::default();
    for a in 0..4 { let mut p = Rp::cst(v[a].clone()); if c != 0 { p = p.add(&Rp::var(a).scale(&qi(c))); } if !p.0.is_empty() { r.0.insert(1 << a, p); } }
    if c != 0 { r.0.insert(1 << 4, Rp::var(4).scale(&qi(c))); } r
}
