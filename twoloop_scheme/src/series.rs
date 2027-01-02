//! Laurent series in e with coefficients that are polynomials in N (any power), n_h and n_l.
use oneloop_live::num::{Real, C};
use crate::colour::{Matrix, Poly};
use std::collections::BTreeMap;
pub const LOW: i32 = -4;
/// Orders e^-4 to e^4.
pub const LEN: usize = 9;
/// Powers of N, n_h, n_l.
pub type Key = (i32, u8, u8);
pub type Coef<T> = [C<T>; LEN];
#[derive(Clone, Debug, Default)]
pub struct Ser<T>(pub BTreeMap<Key, Coef<T>>);
impl<T: Real> Ser<T> {
    pub fn zero() -> Self { Ser(BTreeMap::new()) }
    pub fn add_at(&mut self, k: Key, e: i32, c: C<T>) { if c.is_zero() { return; } let i = e - LOW; if i < LEN as i32 { self.0.entry(k).or_insert([C::ZERO; LEN])[i as usize] += c; } }
    /// Real coefficients from e^`low` on, for one key.
    pub fn real(k: Key, low: i32, v: &[T]) -> Self { let mut s = Self::zero(); for (i, x) in v.iter().enumerate() { s.add_at(k, low + i as i32, C::real(*x)); } s }
    pub fn constant(c: C<T>) -> Self { let mut s = Self::zero(); s.add_at((0, 0, 0), 0, c); s }
    pub fn add(&self, o: &Self) -> Self { let mut r = self.clone(); for (k, v) in &o.0 { let e = r.0.entry(*k).or_insert([C::ZERO; LEN]); for i in 0..LEN { e[i] += v[i]; } } r }
    pub fn scale(&self, f: T) -> Self { self.cscale(C::real(f)) }
    pub fn cscale(&self, f: C<T>) -> Self { Ser(self.0.iter().map(|(k, v)| (*k, v.map(|c| c * f))).collect()) }
    pub fn sub(&self, o: &Self) -> Self { self.add(&o.scale(-T::one())) }
    pub fn mul(&self, o: &Self) -> Self {
        let mut r = Self::zero();
        for (a, x) in &self.0 { for (b, y) in &o.0 {
            let e = r.0.entry((a.0 + b.0, a.1 + b.1, a.2 + b.2)).or_insert([C::ZERO; LEN]);
            for i in 0..LEN { if x[i].is_zero() { continue; } for j in 0..LEN {
                let p = i as i32 + j as i32 + LOW;
                if (0..LEN as i32).contains(&p) { e[p as usize] += x[i] * y[j]; } else if p < 0 { assert!(y[j].is_zero(), "pole beyond e^-4"); }
            } }
        } }
        r
    }
    /// The part e^p of the series, moved to e^0.
    pub fn order(&self, p: i32) -> Self { let mut r = Self::zero(); for (k, v) in &self.0 { r.add_at(*k, 0, v[(p - LOW) as usize]); } r }
    pub fn shift(&self, p: i32) -> Self { let mut r = Self::zero(); for (k, v) in &self.0 { for (i, c) in v.iter().enumerate() { r.add_at(*k, LOW + i as i32 + p, *c); } } r }
    pub fn poly(p: &Poly) -> Self { let mut r = Self::zero(); for (n, c) in p { r.add_at((*n, 0, 0), 0, C::new(T::ratio(c[0].0 as i64, c[0].1 as i64), T::ratio(c[1].0 as i64, c[1].1 as i64))); } r }
    pub fn at(&self, k: Key, e: i32) -> C<T> { self.0.get(&k).map_or(C::ZERO, |v| v[(e - LOW) as usize]) }
}
/// Vector in the colour basis T^a T^b, T^b T^a, delta^ab.
pub type Vect<T> = [Ser<T>; 3];
pub fn vzero<T: Real>() -> Vect<T> { [Ser::zero(), Ser::zero(), Ser::zero()] }
pub fn vadd<T: Real>(a: &Vect<T>, b: &Vect<T>) -> Vect<T> { std::array::from_fn(|i| a[i].add(&b[i])) }
pub fn vsub<T: Real>(a: &Vect<T>, b: &Vect<T>) -> Vect<T> { std::array::from_fn(|i| a[i].sub(&b[i])) }
pub fn vmul<T: Real>(a: &Vect<T>, f: &Ser<T>) -> Vect<T> { std::array::from_fn(|i| a[i].mul(f)) }
pub fn vscale<T: Real>(a: &Vect<T>, f: T) -> Vect<T> { std::array::from_fn(|i| a[i].scale(f)) }
pub fn vorder<T: Real>(a: &Vect<T>, p: i32) -> Vect<T> { std::array::from_fn(|i| a[i].order(p)) }
pub type Operator<T> = [[Ser<T>; 3]; 3];
pub fn operator<T: Real>(m: &Matrix) -> Operator<T> { std::array::from_fn(|r| std::array::from_fn(|c| Ser::poly(&m[r][c]))) }
pub fn apply<T: Real>(m: &Operator<T>, v: &Vect<T>) -> Vect<T> { std::array::from_fn(|r| (0..3).fold(Ser::zero(), |s, c| if m[r][c].0.is_empty() { s } else { s.add(&m[r][c].mul(&v[c])) })) }
pub fn oadd<T: Real>(a: &Operator<T>, b: &Operator<T>) -> Operator<T> { std::array::from_fn(|r| std::array::from_fn(|c| a[r][c].add(&b[r][c]))) }
pub fn oscale<T: Real>(a: &Operator<T>, f: &Ser<T>) -> Operator<T> { std::array::from_fn(|r| std::array::from_fn(|c| a[r][c].mul(f))) }
