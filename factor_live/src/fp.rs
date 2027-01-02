//! fp: real numbers with 256 bits, truncated; complex pairs; exp, ln, Gamma
use std::cmp::Ordering;
#[derive(Clone, Copy, Debug, PartialEq)] pub struct R { pub n: bool, pub e: i64, pub m: [u64; 4] } // (-1)^n m/2^256 2^e, top bit of m[3] set; zero: m[3] = 0
pub const Z: R = R { n: false, e: 0, m: [0; 4] };
#[inline(always)] fn cmpm(a: &[u64; 4], b: &[u64; 4]) -> Ordering { for i in (0..4).rev() { if a[i] != b[i] { return a[i].cmp(&b[i]) } } Ordering::Equal }
impl R {
    #[inline(always)] pub fn is0(&self) -> bool { self.m[3] == 0 }
    pub fn i(x: i64) -> R { if x == 0 { return Z } let u = x.unsigned_abs(); let s = u.leading_zeros(); R { n: x < 0, e: 64 - s as i64, m: [0, 0, 0, u << s] } }
    pub fn u128(x: u128) -> R { if x == 0 { return Z } let s = x.leading_zeros(); let y = x << s; R { n: false, e: 128 - s as i64, m: [0, 0, y as u64, (y >> 64) as u64] } }
    pub fn q(a: i64, b: i64) -> R { R::i(a) / R::i(b) }
    pub fn parse(s: &str) -> R { let f = |s: &str| -> R { let (n, t) = match s.strip_prefix('-') { Some(t) => (true, t), None => (false, s) }; let mut r = Z; let mut den = None; assert!(!t.is_empty(), "empty number"); for c in t.bytes() { if c == b'.' && den.is_none() { den = Some(R::i(1)); continue } assert!(c.is_ascii_digit(), "not a number: {s}"); r = r * R::i(10) + R::i((c - b'0') as i64); if let Some(d) = den.as_mut() { *d = *d * R::i(10) } } if let Some(d) = den { r = r / d } if n { -r } else { r } }; match s.split_once('/') { Some((a, b)) => f(a) / f(b), None => f(s) } }
    pub fn f(&self) -> f64 { if self.is0() { return 0. } let x = self.m[3] as f64 / 18446744073709551616.; let v = if self.e.abs() < 1000 { x * 2f64.powi(self.e as i32) } else if self.e > 0 { f64::INFINITY } else { 0. }; if self.n { -v } else { v } }
    pub fn from_f(x: f64) -> R { if x == 0. { return Z } let b = x.abs().to_bits(); let e = (b >> 52) as i64 - 1023; let m = (b & ((1 << 52) - 1)) | 1 << 52; R { n: x < 0., e: e + 1, m: [0, 0, 0, m << 11] } }
    #[inline(always)] pub fn mul2(mut self, k: i64) -> R { if !self.is0() { self.e += k } self }
    pub fn abs(mut self) -> R { self.n = false; self }
    /// magnitude: exponent of two, very small for zero
    pub fn l2(&self) -> i64 { if self.is0() { -1 << 40 } else { self.e } }
    pub fn recip(self) -> R { assert!(!self.is0(), "1/0"); let mut a = self; let e = a.e; a.e = 0; let mut x = R::from_f(1. / a.f()); for _ in 0..3 { x = x + x * (R::i(1) - a * x) } x.e -= e; x }
    pub fn lt(&self, o: &R) -> bool { (*self - *o).n }
    pub fn floor_i(&self) -> i64 { let x = self.f(); x.round() as i64 }
}
#[inline] fn addm(a: &R, b: &R) -> R { // same sign, a.e >= b.e
    let d = a.e - b.e; if d >= 256 { return *a } let t = shr(&b.m, d as u32); let mut m = [0u64; 4]; let mut c = 0u64; for i in 0..4 { let s = a.m[i] as u128 + t[i] as u128 + c as u128; m[i] = s as u64; c = (s >> 64) as u64 }
    let mut e = a.e; if c != 0 { for i in 0..3 { m[i] = m[i] >> 1 | m[i + 1] << 63 } m[3] = m[3] >> 1 | 1 << 63; e += 1 } R { n: a.n, e, m } }
#[inline(always)] fn shr(m: &[u64; 4], d: u32) -> [u64; 4] { let w = (d / 64) as usize; let s = d % 64; let mut r = [0u64; 4]; for i in 0..4 - w { r[i] = m[i + w] >> s; if s > 0 && i + w + 1 < 4 { r[i] |= m[i + w + 1] << (64 - s) } } r }
#[inline] fn subm(a: &R, b: &R) -> R { // |a| > |b|, result with sign of a
    let d = a.e - b.e; if d >= 256 { return *a } let t = shr(&b.m, d as u32); let mut m = [0u64; 4]; let mut c = 0i128; for i in 0..4 { let s = a.m[i] as i128 - t[i] as i128 + c; m[i] = s as u64; c = s >> 64 }
    let mut e = a.e; let mut w = 0; while w < 4 && m[3] == 0 { m = [0, m[0], m[1], m[2]]; w += 1; e -= 64 } if w == 4 { return Z } let s = m[3].leading_zeros(); if s > 0 { for i in (1..4).rev() { m[i] = m[i] << s | m[i - 1] >> (64 - s) } m[0] <<= s; e -= s as i64 } R { n: a.n, e, m } }
impl std::ops::Add for R { type Output = R; #[inline] fn add(self, b: R) -> R { if self.is0() { return b } if b.is0() { return self } if self.n == b.n { return if self.e >= b.e { addm(&self, &b) } else { addm(&b, &self) } } match self.e.cmp(&b.e).then_with(|| cmpm(&self.m, &b.m)) { Ordering::Equal => Z, Ordering::Greater => subm(&self, &b), _ => subm(&b, &self) } } }
impl std::ops::Neg for R { type Output = R; #[inline(always)] fn neg(mut self) -> R { self.n = !self.n; self } }
impl std::ops::Sub for R { type Output = R; #[inline] fn sub(self, b: R) -> R { self + (-b) } }
impl std::ops::Mul for R { type Output = R; #[inline] fn mul(self, b: R) -> R { if self.is0() || b.is0() { return Z } let mut t = [0u64; 8]; for i in 0..4 { let mut c = 0u128; let x = self.m[i] as u128; for j in 0..4 { let v = x * b.m[j] as u128 + t[i + j] as u128 + c; t[i + j] = v as u64; c = v >> 64 } t[i + 4] = c as u64 }
    let mut e = self.e + b.e; let m = if t[7] >> 63 == 1 { [t[4], t[5], t[6], t[7]] } else { e -= 1; [t[4] << 1 | t[3] >> 63, t[5] << 1 | t[4] >> 63, t[6] << 1 | t[5] >> 63, t[7] << 1 | t[6] >> 63] }; R { n: self.n != b.n, e, m } } }
impl std::ops::Div for R { type Output = R; fn div(self, b: R) -> R { if self.is0() { return Z } let r = b.recip(); let q = self * r; q + (self - q * b) * r } }
impl std::ops::AddAssign for R { #[inline] fn add_assign(&mut self, b: R) { *self = *self + b } }
impl std::ops::SubAssign for R { #[inline] fn sub_assign(&mut self, b: R) { *self = *self - b } }
thread_local! { static K: std::cell::OnceCell<(R, R, R, Vec<R>)> = const { std::cell::OnceCell::new() }; }
fn atan_inv(n: i64) -> R { let mut s = Z; let mut p = R::q(1, n); let n2 = R::i(n * n).recip(); let mut k = 0; while p.l2() > -270 { let t = p * R::i(2 * k + 1).recip(); s = if k % 2 == 0 { s + t } else { s - t }; p = p * n2; k += 1 } s }
fn atanh_inv(n: i64) -> R { let mut s = Z; let mut p = R::q(1, n); let n2 = R::i(n * n).recip(); let mut k = 0; while p.l2() > -270 { s += p * R::i(2 * k + 1).recip(); p = p * n2; k += 1 } s }
/// pi, ln 2, Euler gamma, B_2k/(2k(2k-1))
fn consts<T>(mut f: impl FnMut(&(R, R, R, Vec<R>)) -> T) -> T { K.with(|c| f(c.get_or_init(|| {
    let pi = (atan_inv(5).mul2(2) - atan_inv(239)).mul2(2); let ln2 = (atanh_inv(26) * R::i(18) - atanh_inv(4801) * R::i(2)) + atanh_inv(8749) * R::i(8);
    let nb = 80; let mut b = vec![Z; nb + 1]; b[0] = R::i(1); // Bernoulli through zeta values: B_2k = 2 (2k)!/(2 pi)^2k zeta(2k), exact enough; small k by recursion
    let tp = pi.mul2(1); let mut fac = R::i(1); let mut pw = R::i(1); let mut v = vec![Z]; for k in 1..=nb / 2 { fac = fac * R::i((2 * k as i64 - 1) * (2 * k as i64)); pw = pw * tp * tp; let z = zeta(2 * k as i64, &pi); let bb = (fac * z).mul2(1) / pw; let bb = if k % 2 == 1 { bb } else { -bb }; v.push(bb / R::i((2 * k as i64) * (2 * k as i64 - 1))) }
    // gamma from Brent-McMillan
    let n = 48i64; let nn = R::i(n * n); let mut t = R::i(1); let mut h = Z; let (mut a, mut bs) = (Z, R::i(1)); let ln = |x: R| -> R { lnw(x, &ln2) }; for k in 1..400i64 { t = t * nn / R::i(k * k); h += R::q(1, k); a += t * h; bs += t } let g = a / bs - ln(R::i(n)); (pi, ln2, g, v) }))) }
fn zeta(s: i64, pi: &R) -> R { if s == 2 { return *pi * *pi / R::i(6) } if s == 4 { let p = *pi * *pi; return p * p / R::i(90) } // eta series with Borwein's weights
    let n = 110usize; let mut d = vec![Z; n + 1]; let mut t = R::q(1, n as i64); let mut s0 = t; d[0] = s0 * R::i(n as i64); for i in 1..=n { let i6 = i as i64; let nn = n as i64; t = t * R::i(4 * (nn + i6 - 1) * (nn - i6 + 1)) / R::i((2 * i6) * (2 * i6 - 1)); s0 += t; d[i] = s0 * R::i(nn) }
    let mut r = Z; for k in 0..n { let mut p = R::i(1); for _ in 0..s { p = p * R::i(k as i64 + 1) } let x = (d[k] - d[n]) / p; r = if k % 2 == 0 { r + x } else { r - x } } let f = R::i(1) - R::i(1).mul2(1 - s); -(r / (d[n] * f)) }
fn lnw(x: R, ln2: &R) -> R { assert!(!x.n && !x.is0()); let mut y = x; let mut k = y.e; y.e = 0; if y.f() < 0.75 { y.e = 1; k -= 1 } // y in [0.75, 1.5)
    let l = y.f().ln(); let mut g = R::from_f(l); for _ in 0..3 { let e = expw(-g) * y - R::i(1); g += e - (e * e).mul2(-1) + e * e * e / R::i(3) } g + *ln2 * R::i(k) }
fn expw(x: R) -> R { if x.is0() { return R::i(1) } let y = x.mul2(-12 - x.e.max(0)); let sq = 12 + x.e.max(0); let mut t = R::i(1); let mut s = Z; let mut k = 1; loop { t = t * y / R::i(k); s += t; if t.l2() < -290 { break } k += 1 } for _ in 0..sq { s = s.mul2(1) + s * s } s + R::i(1) }
pub fn pi() -> R { consts(|c| c.0) } pub fn egamma() -> R { consts(|c| c.2) }
pub fn ln(x: R) -> R { let l = consts(|c| c.1); lnw(x, &l) }
pub fn exp(x: R) -> R { let l = consts(|c| c.1); let k = (x.f() / 0.6931471805599453).round() as i64; expw(x - l * R::i(k)).mul2(k) }
pub fn cis(x: R) -> C { let y = x.mul2(-10 - x.e.max(0)); let sq = 10 + x.e.max(0); let (mut c, mut s, mut t) = (Z, Z, R::i(1)); let mut k = 1; loop { t = t * y / R::i(k); match k % 4 { 1 => s += t, 2 => c -= t, 3 => s -= t, _ => c += t } if t.l2() < -300 || t.is0() { break } k += 1 } /* c = cos - 1 */ for _ in 0..sq { let c2 = c.mul2(1) + c * c - s * s; let s2 = (s + s * c).mul2(1); c = c2; s = s2 } C { re: c + R::i(1), im: s } }
/// Gamma for real argument
pub fn gamma(x: R) -> R { let mut f = R::i(1); let mut y = x; while y.f() < 60. { assert!(!y.is0(), "pole of Gamma"); f = f * y; y = y + R::i(1) } let l = ln(y); let mut s = (y - R::q(1, 2)) * l - y + ln(pi().mul2(1)).mul2(-1); let iy = y.recip(); let i2 = iy * iy; let mut p = iy; consts(|c| for k in 1..c.3.len() { let t = c.3[k] * p; if t.l2() < -280 { break } s += t; p = p * i2 }); exp(s) / f }
#[derive(Clone, Copy, Debug, PartialEq)] pub struct C { pub re: R, pub im: R }
pub const CZ: C = C { re: Z, im: Z };
impl C { pub fn r(x: R) -> C { C { re: x, im: Z } } #[inline(always)] pub fn is0(&self) -> bool { self.re.is0() && self.im.is0() } #[inline] pub fn s(self, x: R) -> C { C { re: self.re * x, im: self.im * x } } pub fn inv(self) -> C { let e = self.l2(); let a = C { re: self.re.mul2(-e), im: self.im.mul2(-e) }; let n = (a.re * a.re + a.im * a.im).recip(); C { re: (a.re * n).mul2(-e), im: (-(a.im * n)).mul2(-e) } } pub fn l2(&self) -> i64 { self.re.l2().max(self.im.l2()) } }
impl std::ops::Add for C { type Output = C; #[inline] fn add(self, b: C) -> C { C { re: self.re + b.re, im: self.im + b.im } } }
impl std::ops::Sub for C { type Output = C; #[inline] fn sub(self, b: C) -> C { C { re: self.re - b.re, im: self.im - b.im } } }
impl std::ops::Neg for C { type Output = C; fn neg(self) -> C { C { re: -self.re, im: -self.im } } }
impl std::ops::Mul for C { type Output = C; #[inline] fn mul(self, b: C) -> C { if self.im.is0() { return b.s(self.re) } if b.im.is0() { return self.s(b.re) } C { re: self.re * b.re - self.im * b.im, im: self.re * b.im + self.im * b.re } } }
impl std::ops::AddAssign for C { #[inline] fn add_assign(&mut self, b: C) { self.re += b.re; self.im += b.im } }
impl std::ops::SubAssign for C { #[inline] fn sub_assign(&mut self, b: C) { self.re -= b.re; self.im -= b.im } }
/// decimal string with d digits
pub fn dec(x: R, d: usize) -> String { if x.is0() { return "0".into() } let l10 = (x.e as f64 - 1. + (x.m[3] as f64 / 9223372036854775808.).log2()) * 0.30102999566398119521; let mut k = l10.floor() as i64; let p10 = |k: i64| { let mut r = R::i(1); let mut b = R::i(10); let mut n = k.unsigned_abs(); while n > 0 { if n & 1 == 1 { r = r * b } b = b * b; n >>= 1 } if k < 0 { r.recip() } else { r } };
    let mut y = x.abs() * p10(d as i64 - 1 - k); if y.f() >= 10f64.powi(d as i32) * (1. - 1e-15) && !(y - p10(d as i64)).n { k += 1; y = x.abs() * p10(d as i64 - 1 - k) } y += R::q(1, 2); let sh = 256 - y.e; if sh < 0 { return "?".into() } let mut m = shr(&y.m, sh as u32); let mut s = vec![]; while m != [0; 4] { let mut r = 0u128; for i in (0..4).rev() { let v = r << 64 | m[i] as u128; m[i] = (v / 10) as u64; r = v % 10 } s.push(b'0' + r as u8) } s.reverse(); let s = String::from_utf8(s).unwrap(); if s.len() > d { k += 1 } format!("{}{}.{}e{}", if x.n { "-" } else { "" }, &s[..1], &s[1..d.min(s.len())], k) }
