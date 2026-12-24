//! Working number types: f64, double-double, Fp<N>. Complex numbers over them.
use crate::tri6::fpx::{Ctx, Fp, C};
use std::ops::*;
pub type Hp = Fp<6>;
pub trait Real: Copy + Send + Sync + std::fmt::Debug + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Neg<Output = Self> + AddAssign + SubAssign + 'static {
    const NAME: &'static str; const DIGITS: f64;
    fn f(x: f64) -> Self; fn hp(x: &Hp) -> Self;
    /// hp, with inexact numbers moved by one unit in the last place when j is set (makes the rounding of two runs independent)
    fn hpj(x: &Hp, j: bool) -> Self; fn to_hp(&self) -> Hp; fn to_f64(&self) -> f64; fn recip(self) -> Self;
    #[inline] fn zero() -> Self { Self::f(0.0) }
    #[inline] fn one() -> Self { Self::f(1.0) }
    #[inline] fn is_zero(&self) -> bool { self.to_f64() == 0.0 }
    #[inline] fn mf(self, k: f64) -> Self { self * Self::f(k) }
}
/// equal up to the noise of the high-precision input
fn exact(v: &Hp, x: &Hp) -> bool { let d = *v - *x; d.is_zero() || x.is_zero() || d.log2() < x.log2() - 250.0 }
impl Real for f64 { const NAME: &'static str = "f64"; const DIGITS: f64 = 15.9;
    #[inline] fn f(x: f64) -> f64 { x } fn hp(x: &Hp) -> f64 { x.to_f64() }
    fn hpj(x: &Hp, j: bool) -> f64 { let v = x.to_f64(); if !j || exact(&Hp::from_f64(v), x) { v } else { v * (1.0 + if (v.to_bits() << 12).count_ones() % 2 == 0 { f64::EPSILON } else { -f64::EPSILON }) } }
    fn to_hp(&self) -> Hp { Hp::from_f64(*self) } #[inline] fn to_f64(&self) -> f64 { *self } #[inline] fn recip(self) -> f64 { 1.0 / self } }
impl<const N: usize> Real for Fp<N> { const NAME: &'static str = "Fp"; const DIGITS: f64 = 19.2 * N as f64;
    fn f(x: f64) -> Self { Fp::from_f64(x) } fn hp(x: &Hp) -> Self { crate::tri6::fpx::conv(x) } fn hpj(x: &Hp, _: bool) -> Self { Self::hp(x) } fn to_hp(&self) -> Hp { crate::tri6::fpx::conv(self) } fn to_f64(&self) -> f64 { Fp::to_f64(self) } fn recip(self) -> Self { Fp::recip(&self) } fn is_zero(&self) -> bool { Fp::is_zero(self) } }
/// unevaluated sum of two doubles (needs fused multiply-add in hardware for speed)
#[derive(Clone, Copy, Debug)]
pub struct Dd(pub f64, pub f64);
#[inline(always)] fn qts(a: f64, b: f64) -> Dd { let s = a + b; Dd(s, b - (s - a)) }
#[inline(always)] fn ts(a: f64, b: f64) -> (f64, f64) { let s = a + b; let t = s - a; (s, (a - (s - t)) + (b - t)) }
impl Add for Dd { type Output = Dd; #[inline(always)] fn add(self, o: Dd) -> Dd { let (s, e) = ts(self.0, o.0); let (t, f) = ts(self.1, o.1); let r = qts(s, e + t); qts(r.0, r.1 + f) } }
impl Neg for Dd { type Output = Dd; #[inline(always)] fn neg(self) -> Dd { Dd(-self.0, -self.1) } }
impl Sub for Dd { type Output = Dd; #[inline(always)] fn sub(self, o: Dd) -> Dd { self + (-o) } }
impl Mul for Dd { type Output = Dd; #[inline(always)] fn mul(self, o: Dd) -> Dd { let p = self.0 * o.0; let e = self.0.mul_add(o.0, -p); qts(p, e + self.0.mul_add(o.1, self.1 * o.0)) } }
impl AddAssign for Dd { #[inline(always)] fn add_assign(&mut self, o: Dd) { *self = *self + o } }
impl SubAssign for Dd { #[inline(always)] fn sub_assign(&mut self, o: Dd) { *self = *self - o } }
impl Real for Dd { const NAME: &'static str = "dd"; const DIGITS: f64 = 31.5;
    #[inline] fn f(x: f64) -> Dd { Dd(x, 0.0) }
    fn hp(x: &Hp) -> Dd { let a = x.to_f64(); let b = (*x - Hp::from_f64(a)).to_f64(); qts(a, b) }
    fn hpj(x: &Hp, j: bool) -> Dd { let v = Self::hp(x); if !j || exact(&v.to_hp(), x) { v } else { let e = v.0.abs() * 2.5e-32; qts(v.0, v.1 + if ((v.0.to_bits() ^ v.1.to_bits()) << 12).count_ones() % 2 == 0 { e } else { -e }) } }
    fn to_hp(&self) -> Hp { Hp::from_f64(self.0) + Hp::from_f64(self.1) }
    #[inline] fn to_f64(&self) -> f64 { self.0 }
    #[inline] fn recip(self) -> Dd { let q = 1.0 / self.0; let r = Dd(1.0, 0.0) - self * Dd(q, 0.0); let q2 = r.0 / self.0; let r = r - self * Dd(q2, 0.0); let q3 = r.0 / self.0; let s = qts(q, q2); s + Dd(q3, 0.0) }
    #[inline] fn mf(self, k: f64) -> Dd { let p = self.0 * k; let e = self.0.mul_add(k, -p); qts(p, self.1.mul_add(k, e)) } }

#[derive(Clone, Copy, Debug)]
pub struct Cx<R> { pub re: R, pub im: R }
impl<R: Real> Cx<R> {
    #[inline] pub fn new(re: R, im: R) -> Self { Cx { re, im } }
    #[inline] pub fn zero() -> Self { Cx { re: R::zero(), im: R::zero() } }
    #[inline] pub fn one() -> Self { Cx { re: R::one(), im: R::zero() } }
    #[inline] pub fn real(x: R) -> Self { Cx { re: x, im: R::zero() } }
    #[inline] pub fn sc(self, k: R) -> Self { Cx { re: self.re * k, im: self.im * k } }
    #[inline] pub fn mf(self, k: f64) -> Self { Cx { re: self.re.mf(k), im: self.im.mf(k) } }
    #[inline] pub fn recip(self) -> Self { let n = (self.re * self.re + self.im * self.im).recip(); Cx { re: self.re * n, im: -(self.im * n) } }
    pub fn f(&self) -> (f64, f64) { (self.re.to_f64(), self.im.to_f64()) }
    pub fn abs(&self) -> f64 { let (a, b) = self.f(); a.hypot(b) }
    pub fn hp(x: &C<6>) -> Self { Cx { re: R::hp(&x.re), im: R::hp(&x.im) } }
    pub fn hpj(x: &C<6>, j: bool) -> Self { Cx { re: R::hpj(&x.re, j), im: R::hpj(&x.im, j) } }
    pub fn to_hp(&self) -> C<6> { C { re: self.re.to_hp(), im: self.im.to_hp() } }
    pub fn ln(&self, cx: &Ctx<6>) -> Self { Self::hp(&cx.cln(&self.to_hp())) }
}
impl<R: Real> Add for Cx<R> { type Output = Self; #[inline] fn add(self, o: Self) -> Self { Cx { re: self.re + o.re, im: self.im + o.im } } }
impl<R: Real> Sub for Cx<R> { type Output = Self; #[inline] fn sub(self, o: Self) -> Self { Cx { re: self.re - o.re, im: self.im - o.im } } }
impl<R: Real> Neg for Cx<R> { type Output = Self; #[inline] fn neg(self) -> Self { Cx { re: -self.re, im: -self.im } } }
impl<R: Real> Mul for Cx<R> { type Output = Self; #[inline] fn mul(self, o: Self) -> Self { Cx { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re } } }
impl<R: Real> AddAssign for Cx<R> { #[inline] fn add_assign(&mut self, o: Self) { *self = *self + o } }
impl<R: Real> SubAssign for Cx<R> { #[inline] fn sub_assign(&mut self, o: Self) { *self = *self - o } }
