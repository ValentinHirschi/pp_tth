//! Number types: double-double (about 32 digits), fixed 256-bit floats, complex numbers.
use crate::fl::Fl;
use std::fmt::Debug;
use std::ops::*;

/// What the engine needs from a real number type.
pub trait Real:
    Copy + Debug + Send + Sync + 'static + PartialEq + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Div<Output = Self> + Neg<Output = Self> + AddAssign + SubAssign + MulAssign
{
    /// Bits of the significand that can be relied on.
    const BITS: u32;
    const ZERO: Self;
    fn from_f64(v: f64) -> Self;
    fn to_f64(self) -> f64;
    fn sqrt(self) -> Self;
    /// Product with a power of two.
    fn mul_pow2(self, k: i32) -> Self;
    fn int(v: i64) -> Self { Self::from_f64(v as f64) }
    fn ratio(a: i64, b: i64) -> Self { Self::int(a) / Self::int(b) }
    fn one() -> Self { Self::from_f64(1.0) }
    fn is_zero(self) -> bool { self == Self::ZERO }
    fn abs(self) -> Self { if self.to_f64() < 0.0 { -self } else { self } }
    fn recip(self) -> Self { Self::one() / self }
    fn half(self) -> Self { self.mul_pow2(-1) }
    /// Reads a plain decimal number.
    fn parse(s: &str) -> Option<Self> {
        let s = s.trim();
        let (man, ex) = match s.find(['e', 'E']) { Some(i) => (&s[..i], s[i + 1..].parse::<i32>().ok()?), None => (s, 0) };
        let (neg, man) = match man.strip_prefix('-') { Some(m) => (true, m), None => (false, man.strip_prefix('+').unwrap_or(man)) };
        let (mut v, mut dec, mut seen, ten) = (Self::ZERO, 0i32, false, Self::int(10));
        if man.is_empty() { return None; }
        for c in man.chars() {
            if c == '.' { if seen { return None; } seen = true; continue; }
            v = v * ten + Self::int(c.to_digit(10)? as i64);
            if seen { dec += 1; }
        }
        let (mut p, e) = (Self::one(), ex - dec);
        for _ in 0..e.unsigned_abs() { p = p * ten; }
        v = if e < 0 { v / p } else { v * p };
        Some(if neg { -v } else { v })
    }
    fn exp(self) -> Self {
        // e^x = (e^(x/2^12))^(2^12), Taylor series for the small argument.
        let r = self.mul_pow2(-12);
        let (mut s, mut t, mut n) = (Self::ZERO, Self::one(), 1);
        // Sum e^r - 1 to keep the small part, then square 12 times: (1+s)^2 - 1 = 2s + s^2.
        loop {
            t = t * r / Self::int(n);
            s += t;
            n += 1;
            if t.to_f64().abs() < 0.5f64.powi(Self::BITS as i32 + 16) || n > 200 { break; }
        }
        for _ in 0..12 { s = s.mul_pow2(1) + s * s; }
        s + Self::one()
    }
    fn ln(self) -> Self {
        let mut y = Self::from_f64(self.to_f64().ln());
        for _ in 0..4 { let e = y.exp(); y += (self - e) / (self + e) * Self::int(2); }
        y
    }
    fn pi() -> Self { Self::parse("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803").unwrap() }
    fn zeta3() -> Self { Self::parse("1.20205690315959428539973816151144999076498629234049888179227155534183820578631309").unwrap() }
}

impl Real for f64 {
    const BITS: u32 = 52;
    const ZERO: f64 = 0.0;
    fn from_f64(v: f64) -> f64 { v }
    fn to_f64(self) -> f64 { self }
    fn sqrt(self) -> f64 { f64::sqrt(self) }
    fn mul_pow2(self, k: i32) -> f64 { self * 2f64.powi(k) }
}

/// Unevaluated sum of two doubles.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dd(pub f64, pub f64);

#[inline(always)]
fn quick(a: f64, b: f64) -> Dd { let s = a + b; Dd(s, b - (s - a)) }
#[inline(always)]
fn two_sum(a: f64, b: f64) -> (f64, f64) { let s = a + b; let t = s - a; (s, (a - (s - t)) + (b - t)) }
#[cfg(target_feature = "fma")]
#[inline(always)]
fn two_prod(a: f64, b: f64) -> (f64, f64) { let p = a * b; (p, a.mul_add(b, -p)) }
#[cfg(not(target_feature = "fma"))]
#[inline(always)]
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    const S: f64 = 134217729.0;
    let p = a * b;
    let (x, y) = (S * a, S * b);
    let (ah, bh) = (x - (x - a), y - (y - b));
    let (al, bl) = (a - ah, b - bh);
    (p, ((ah * bh - p) + ah * bl + al * bh) + al * bl)
}
impl Add for Dd {
    type Output = Dd;
    #[inline(always)]
    fn add(self, o: Dd) -> Dd {
        let (s, e) = two_sum(self.0, o.0);
        let (t, f) = two_sum(self.1, o.1);
        let r = quick(s, e + t);
        quick(r.0, r.1 + f)
    }
}
impl Neg for Dd { type Output = Dd; #[inline(always)] fn neg(self) -> Dd { Dd(-self.0, -self.1) } }
impl Sub for Dd { type Output = Dd; #[inline(always)] fn sub(self, o: Dd) -> Dd { self + (-o) } }
impl Mul for Dd {
    type Output = Dd;
    #[inline(always)]
    fn mul(self, o: Dd) -> Dd { let (p, e) = two_prod(self.0, o.0); quick(p, e + (self.0 * o.1 + self.1 * o.0)) }
}
impl Div for Dd {
    type Output = Dd;
    #[inline]
    fn div(self, o: Dd) -> Dd {
        let q = self.0 / o.0;
        let r = self - o * Dd(q, 0.0);
        let q2 = r.0 / o.0;
        let r = r - o * Dd(q2, 0.0);
        let s = quick(q, q2);
        s + Dd(r.0 / o.0, 0.0)
    }
}
impl AddAssign for Dd { #[inline(always)] fn add_assign(&mut self, o: Dd) { *self = *self + o; } }
impl SubAssign for Dd { #[inline(always)] fn sub_assign(&mut self, o: Dd) { *self = *self - o; } }
impl MulAssign for Dd { #[inline(always)] fn mul_assign(&mut self, o: Dd) { *self = *self * o; } }
impl Real for Dd {
    const BITS: u32 = 104;
    const ZERO: Dd = Dd(0.0, 0.0);
    #[inline]
    fn from_f64(v: f64) -> Dd { Dd(v, 0.0) }
    #[inline]
    fn to_f64(self) -> f64 { self.0 }
    fn sqrt(self) -> Dd {
        if self.0 <= 0.0 { return Dd::ZERO; }
        let x = Dd(self.0.sqrt(), 0.0);
        let x = (x + self / x).half();
        (x + self / x).half()
    }
    #[inline]
    fn mul_pow2(self, k: i32) -> Dd { let f = 2f64.powi(k); Dd(self.0 * f, self.1 * f) }
}

/// 256-bit floating point.
pub type Q256 = Fl<4>;
impl PartialEq for Q256 { fn eq(&self, o: &Self) -> bool { (*self - *o).is_zero() } }
impl Real for Q256 {
    const BITS: u32 = 250;
    const ZERO: Self = Fl::<4>::ZERO;
    fn from_f64(v: f64) -> Self { Fl::from_f64_any(v) }
    fn to_f64(self) -> f64 { Fl::to_f64(&self) }
    fn sqrt(self) -> Self { if self.is_pos() { Fl::sqrt(&self) } else { Self::ZERO } }
    fn mul_pow2(self, k: i32) -> Self { self.shl(k as i64) }
    fn abs(self) -> Self { Fl::abs(self) }
    fn is_zero(self) -> bool { Fl::is_zero(&self) }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct C<T> { pub re: T, pub im: T }
impl<T: Real> C<T> {
    pub const ZERO: Self = C { re: T::ZERO, im: T::ZERO };
    #[inline(always)] pub fn new(re: T, im: T) -> Self { C { re, im } }
    #[inline(always)] pub fn real(re: T) -> Self { C { re, im: T::ZERO } }
    pub fn one() -> Self { Self::real(T::one()) }
    #[inline(always)] pub fn is_zero(&self) -> bool { self.re.is_zero() && self.im.is_zero() }
    #[inline(always)] pub fn conj(self) -> Self { C { re: self.re, im: -self.im } }
    /// Product with i^k.
    #[inline(always)]
    pub fn mul_i(self, k: u8) -> Self { match k & 3 { 0 => self, 1 => C { re: -self.im, im: self.re }, 2 => -self, _ => C { re: self.im, im: -self.re } } }
    #[inline(always)] pub fn scale(self, k: T) -> Self { C { re: self.re * k, im: self.im * k } }
    pub fn norm2(self) -> T { self.re * self.re + self.im * self.im }
    pub fn recip(self) -> Self { let n = self.norm2().recip(); C { re: self.re * n, im: -(self.im * n) } }
    pub fn f64(self) -> C<f64> { C { re: self.re.to_f64(), im: self.im.to_f64() } }
    pub fn abs_f64(self) -> f64 { self.re.to_f64().hypot(self.im.to_f64()) }
}
impl<T: Real> Add for C<T> { type Output = Self; #[inline(always)] fn add(self, o: Self) -> Self { C { re: self.re + o.re, im: self.im + o.im } } }
impl<T: Real> Sub for C<T> { type Output = Self; #[inline(always)] fn sub(self, o: Self) -> Self { C { re: self.re - o.re, im: self.im - o.im } } }
impl<T: Real> Mul for C<T> { type Output = Self; #[inline(always)] fn mul(self, o: Self) -> Self { C { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re } } }
impl<T: Real> Neg for C<T> { type Output = Self; #[inline(always)] fn neg(self) -> Self { C { re: -self.re, im: -self.im } } }
impl<T: Real> AddAssign for C<T> { #[inline(always)] fn add_assign(&mut self, o: Self) { *self = *self + o; } }
impl<T: Real> SubAssign for C<T> { #[inline(always)] fn sub_assign(&mut self, o: Self) { *self = *self - o; } }

/// Laurent series in e: coefficient `i` belongs to e^(i-2). Products are written out where they are needed.
#[derive(Clone, Copy, Debug)]
pub struct Eps<T, const L: usize>(pub [C<T>; L]);
impl<T: Real, const L: usize> Eps<T, L> {
    pub const ZERO: Self = Eps([C::ZERO; L]);
    /// Adds to one coefficient.
    pub fn plus(mut self, i: usize, c: C<T>) -> Self { self.0[i] += c; self }
    #[inline] pub fn is_zero(&self) -> bool { self.0.iter().all(|c| c.is_zero()) }
    #[inline(always)] pub fn add_scaled(&mut self, o: &Self, k: T) { for i in 0..L { self.0[i] += o.0[i].scale(k); } }
    #[inline(always)] pub fn add_cscaled(&mut self, o: &Self, k: C<T>) { for i in 0..L { self.0[i] += o.0[i] * k; } }
    #[inline] pub fn scale(&self, k: T) -> Self { let mut r = *self; for x in &mut r.0 { *x = x.scale(k); } r }
    #[inline] pub fn cmul(&self, k: C<T>) -> Self { let mut r = *self; for x in &mut r.0 { *x = *x * k; } r }
    /// Product with a + b e.
    #[inline] pub fn lin(&self, a: T, b: T) -> Self { let mut r = self.scale(a); for i in 1..L { r.0[i] += self.0[i - 1].scale(b); } r }
    /// Quotient by a + b e, a != 0.
    #[inline] pub fn div_lin(&self, a: T, b: T) -> Self {
        let (inv, mut r) = (a.recip(), Self::ZERO);
        for i in 0..L { let mut v = self.0[i]; if i > 0 { v -= r.0[i - 1].scale(b); } r.0[i] = v.scale(inv); }
        r
    }
    /// Quotient by e; the highest order is lost and set to zero.
    #[inline] pub fn div_e(&self) -> Self { let mut r = Self::ZERO; r.0[..L - 1].copy_from_slice(&self.0[1..]); r }
    #[inline] pub fn mul_e(&self) -> Self { let mut r = Self::ZERO; r.0[1..].copy_from_slice(&self.0[..L - 1]); r }
    /// Product with a power series p0 + p1 e + ...
    pub fn mul_pow(&self, p: &[C<T>]) -> Self {
        let mut r = Self::ZERO;
        for (j, q) in p.iter().enumerate().take(L) { for i in 0..L - j { r.0[i + j] += self.0[i] * *q; } }
        r
    }
    /// Quotient by a power series with p[0] != 0.
    pub fn div_pow(&self, p: &[C<T>]) -> Self {
        let (inv, mut r) = (p[0].recip(), Self::ZERO);
        for i in 0..L { let mut v = self.0[i]; for j in 1..=i.min(p.len() - 1) { v -= p[j] * r.0[i - j]; } r.0[i] = v * inv; }
        r
    }
}
impl<T: Real, const L: usize> Add for Eps<T, L> { type Output = Self; #[inline(always)] fn add(mut self, o: Self) -> Self { for i in 0..L { self.0[i] += o.0[i]; } self } }
impl<T: Real, const L: usize> Sub for Eps<T, L> { type Output = Self; #[inline(always)] fn sub(mut self, o: Self) -> Self { for i in 0..L { self.0[i] -= o.0[i]; } self } }
impl<T: Real, const L: usize> Neg for Eps<T, L> { type Output = Self; fn neg(mut self) -> Self { for x in &mut self.0 { *x = -*x; } self } }

/// Coefficients of exp(e l), `n` terms.
pub fn exp_e<T: Real>(l: C<T>, n: usize) -> Vec<C<T>> {
    let mut r = vec![C::one()];
    for i in 1..n { let v = r[i - 1] * l; r.push(v.scale(T::ratio(1, i as i64))); }
    r
}

/// Coefficients of exp(gamma e) Gamma(1+e), up to six terms.
pub fn gamma_series<T: Real>(n: usize) -> Vec<C<T>> {
    let pi2 = T::pi() * T::pi();
    let z = [T::ZERO, T::ZERO, pi2 / T::int(6), T::zeta3(), pi2 * pi2 / T::int(90),
        T::parse("1.03692775514336992633136548645703416805708091950191281197419267790380358978628").unwrap()];
    // log = sum_k (-1)^k zeta(k) e^k / k
    let mut r = vec![T::one()];
    for m in 1..n {
        let mut v = T::ZERO;
        for k in 2..=m { let t = z[k] * r[m - k]; v = if k % 2 == 0 { v + t } else { v - t }; }
        r.push(v / T::int(m as i64));
    }
    r.into_iter().map(C::real).collect()
}

/// Solves A x = b for several right-hand sides with full pivoting. Returns the solutions and the determinant.
pub fn solve<T: Real>(a: &[Vec<T>], b: &[Vec<T>]) -> Option<(Vec<Vec<T>>, T)> {
    let n = a.len();
    let mut m: Vec<Vec<T>> = (0..n).map(|i| a[i].iter().copied().chain(b.iter().map(|r| r[i])).collect()).collect();
    let mut col: Vec<usize> = (0..n).collect();
    let mut det = T::one();
    for k in 0..n {
        let (mut best, mut pi, mut pj) = (0.0, k, k);
        for i in k..n { for j in k..n { let v = m[i][j].to_f64().abs(); if v > best { best = v; pi = i; pj = j; } } }
        if best == 0.0 { return None; }
        if pi != k { m.swap(pi, k); det = -det; }
        if pj != k { for r in m.iter_mut() { r.swap(pj, k); } col.swap(pj, k); det = -det; }
        det *= m[k][k];
        let inv = m[k][k].recip();
        for i in k + 1..n {
            if m[i][k].is_zero() { continue; }
            let f = m[i][k] * inv;
            for j in k..n + b.len() { let t = m[k][j]; m[i][j] -= f * t; }
        }
    }
    let mut out = vec![];
    for r in 0..b.len() {
        let mut y = vec![T::ZERO; n];
        for i in (0..n).rev() {
            let mut v = m[i][n + r];
            for j in i + 1..n { v -= m[i][j] * y[j]; }
            y[i] = v / m[i][i];
        }
        let mut x = vec![T::ZERO; n];
        for i in 0..n { x[col[i]] = y[i]; }
        out.push(x);
    }
    Some((out, det))
}
impl<T: Real> C<T> { pub fn half_c(self) -> Self { C { re: self.re.half(), im: self.im.half() } } }
