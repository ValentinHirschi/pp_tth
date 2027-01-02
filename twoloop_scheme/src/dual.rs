//! Numbers with a first derivative with respect to the mass of the inner top lines, m = 1 + delta.
use oneloop_live::num::{Real, Wide};
use std::ops::*;
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Du<T> { pub v: T, pub d: T }
impl<T: Real> Add for Du<T> { type Output = Self; fn add(self, o: Self) -> Self { Du { v: self.v + o.v, d: self.d + o.d } } }
impl<T: Real> Sub for Du<T> { type Output = Self; fn sub(self, o: Self) -> Self { Du { v: self.v - o.v, d: self.d - o.d } } }
impl<T: Real> Neg for Du<T> { type Output = Self; fn neg(self) -> Self { Du { v: -self.v, d: -self.d } } }
impl<T: Real> Mul for Du<T> { type Output = Self; fn mul(self, o: Self) -> Self { Du { v: self.v * o.v, d: if self.d.is_zero() && o.d.is_zero() { T::ZERO } else { self.v * o.d + self.d * o.v } } } }
impl<T: Real> Div for Du<T> { type Output = Self; fn div(self, o: Self) -> Self { let q = self.v / o.v; Du { v: q, d: if self.d.is_zero() && o.d.is_zero() { T::ZERO } else { (self.d - q * o.d) / o.v } } } }
impl<T: Real> AddAssign for Du<T> { fn add_assign(&mut self, o: Self) { *self = *self + o; } }
impl<T: Real> SubAssign for Du<T> { fn sub_assign(&mut self, o: Self) { *self = *self - o; } }
impl<T: Real> MulAssign for Du<T> { fn mul_assign(&mut self, o: Self) { *self = *self * o; } }
impl<T: Real> Real for Du<T> {
    const BITS: u32 = T::BITS;
    const ZERO: Self = Du { v: T::ZERO, d: T::ZERO };
    fn from_f64(v: f64) -> Self { Du { v: T::from_f64(v), d: T::ZERO } }
    fn to_f64(self) -> f64 { self.v.to_f64() }
    fn sqrt(self) -> Self { let r = self.v.sqrt(); Du { v: r, d: if self.d.is_zero() { T::ZERO } else { self.d / r.mul_pow2(1) } } }
    fn mul_pow2(self, k: i32) -> Self { Du { v: self.v.mul_pow2(k), d: self.d.mul_pow2(k) } }
    fn is_zero(self) -> bool { self.v.is_zero() && self.d.is_zero() }
    /// Derivative one for a massive line, nothing for a massless one.
    fn line_mass(m: u8) -> Self { Du { v: T::line_mass(m), d: T::int(m as i64) } }
    fn from_wide(w: &Wide) -> Self { Du { v: T::from_wide(w), d: T::ZERO } }
    fn wide(self) -> Wide { self.v.wide() }
}
