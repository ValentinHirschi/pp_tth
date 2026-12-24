//! A 256-bit float with the operations that the exact algebra of the other modules uses on rational numbers, so that the same source text runs on it.
//! Exact zeros must stay zeros, because the algebra drops empty terms and picks pivots: a sum that cancels by more than 200 bits is set to zero.
//! Whatever is left of the rounding is far below the 128-bit numbers of the integrals.
use crate::dressed::fpx::Fp;
use numerica::domains::{integer::Integer, rational::Rational};
use std::ops::*;
#[derive(Clone, Copy, Debug)]
pub struct R(pub Fp<4>);
const SNAP: i64 = 200;
impl R {
    pub fn zero() -> R { R(Fp::ZERO) }
    pub fn is_zero(&self) -> bool { self.0.is_zero() }
    pub fn is_negative(&self) -> bool { self.0.is_neg() && !self.0.is_zero() }
    pub fn inv(&self) -> R { assert!(!self.is_zero(), "division by zero"); R(self.0.recip()) }
    pub fn neg(&self) -> R { R(-self.0) }
    pub fn to_f64(&self) -> f64 { self.0.to_f64() }
    /// the float as an exact rational number
    pub fn rat(&self) -> Rational {
        if self.is_zero() { return Rational::zero(); } let mut i = Integer::zero(); let b = Integer::from(1u64 << 32); for l in self.0.m.iter().rev() { i = &(&i * &b) + &Integer::from(l >> 32); i = &(&i * &b) + &Integer::from(l & 0xffff_ffff); }
        // value = m * 2^(e - 256) or a fixed offset of it, taken from the number one
        let one = Fp::<4>::one(); let sh = self.0.e - one.e - 255; let p = |k: i64| Integer::from(2i64).pow(k as u64); let r = if sh >= 0 { Rational::from(&i * &p(sh)) } else { &Rational::from(i) / &Rational::from(p(-sh)) }; if self.0.neg { r.neg() } else { r }
    }
}
/// the first N words
pub fn cut<const N: usize>(x: &R) -> Fp<N> { let mut m = [0u64; N]; for i in 0..N.min(4) { m[N - 1 - i] = x.0.m[3 - i]; } Fp { neg: x.0.neg, e: x.0.e, m } }
fn sum(a: &R, b: Fp<4>) -> R { let r = a.0 + b; if a.is_zero() || b.is_zero() || r.is_zero() { return R(r); } if r.e < a.0.e.max(b.e) - SNAP { R::zero() } else { R(r) } }
impl From<i64> for R { fn from(x: i64) -> R { R(Fp::from_i64(x)) } }
impl From<(i64, i64)> for R { fn from(x: (i64, i64)) -> R { R(Fp::from_i64(x.0).div(&Fp::from_i64(x.1))) } }
impl From<&Rational> for R { fn from(x: &Rational) -> R { if x.is_zero() { R::zero() } else { R(Fp::from_rat(x)) } } }
impl PartialEq for R { fn eq(&self, o: &R) -> bool { (self.is_zero() && o.is_zero()) || (self.0.neg == o.0.neg && self.0.e == o.0.e && self.0.m == o.0.m) } }
macro_rules! op { ($t:ident, $f:ident, $x:ident, $y:ident, $e:expr) => {
    impl $t<&R> for &R { type Output = R; #[inline] fn $f(self, o: &R) -> R { let ($x, $y) = (self, o); $e } } impl $t<R> for R { type Output = R; #[inline] fn $f(self, o: R) -> R { (&self).$f(&o) } }
    impl $t<&R> for R { type Output = R; #[inline] fn $f(self, o: &R) -> R { (&self).$f(o) } } impl $t<R> for &R { type Output = R; #[inline] fn $f(self, o: R) -> R { self.$f(&o) } } } }
op!(Add, add, x, y, sum(x, y.0)); op!(Sub, sub, x, y, sum(x, -y.0)); op!(Mul, mul, x, y, if x.is_zero() || y.is_zero() { R::zero() } else { R(x.0 * y.0) }); op!(Div, div, x, y, { assert!(!y.is_zero(), "division by zero"); if x.is_zero() { R::zero() } else { R(x.0.div(&y.0)) } });
impl AddAssign<&R> for R { fn add_assign(&mut self, o: &R) { *self = &*self + o; } } impl SubAssign<&R> for R { fn sub_assign(&mut self, o: &R) { *self = &*self - o; } }
impl AddAssign<R> for R { fn add_assign(&mut self, o: R) { *self = &*self + &o; } } impl SubAssign<R> for R { fn sub_assign(&mut self, o: R) { *self = &*self - &o; } }
