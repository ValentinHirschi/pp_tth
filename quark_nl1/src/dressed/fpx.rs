//! Fixed-size binary floating point numbers (N limbs of 64 bits) and complex numbers.
//! value = (-1)^neg * 0.m * 2^e with the top bit of m[N-1] set, or m = 0.
//! Everything here is written from textbook algorithms; no external float library is used.
use numerica::domains::integer::Integer;
use numerica::domains::rational::Rational;
use std::ops::{Add, AddAssign, Mul, Neg, Sub, SubAssign};

const MX: usize = 26;

#[derive(Clone, Copy, Debug)]
pub struct Fp<const N: usize> {
    pub neg: bool,
    pub e: i64,
    pub m: [u64; N],
}

impl<const N: usize> Fp<N> {
    pub const ZERO: Self = Fp { neg: false, e: 0, m: [0; N] };
    #[inline]
    pub fn is_zero(&self) -> bool {
        self.m[N - 1] == 0
    }
    pub fn from_u64(x: u64) -> Self {
        if x == 0 {
            return Self::ZERO;
        }
        let lz = x.leading_zeros();
        let mut m = [0u64; N];
        m[N - 1] = x << lz;
        Fp { neg: false, e: 64 - lz as i64, m }
    }
    pub fn from_i64(x: i64) -> Self {
        let mut r = Self::from_u64(x.unsigned_abs());
        r.neg = x < 0;
        r
    }
    pub fn one() -> Self {
        Self::from_u64(1)
    }
    pub fn from_f64(x: f64) -> Self {
        if x == 0.0 {
            return Self::ZERO;
        }
        assert!(x.is_finite(), "from_f64 of a non-finite value");
        let mut y = x.abs();
        let mut sh = 0i64;
        if y < 1e-290 {
            y *= 2f64.powi(200);
            sh = -200;
        }
        let b = y.to_bits();
        let ex = ((b >> 52) & 0x7ff) as i64 - 1023;
        let mant = (b & ((1u64 << 52) - 1)) | (1u64 << 52);
        let mut m = [0u64; N];
        m[N - 1] = mant << 11;
        Fp { neg: x < 0.0, e: ex + 1 + sh, m }
    }
    pub fn to_f64(&self) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let mut v = self.m[N - 1] as f64;
        if N > 1 {
            v += self.m[N - 2] as f64 / 18446744073709551616.0;
        }
        let ex = self.e - 64;
        let r = if ex > 900 {
            f64::INFINITY
        } else if ex < -1000 {
            0.0
        } else {
            v * 2f64.powi(ex as i32)
        };
        if self.neg {
            -r
        } else {
            r
        }
    }
    /// log2 of the magnitude (approximate), -inf for zero
    pub fn log2(&self) -> f64 {
        if self.is_zero() {
            return f64::NEG_INFINITY;
        }
        self.e as f64 + (self.m[N - 1] as f64 / 18446744073709551616.0).log2()
    }
    #[inline]
    fn cmp_abs(&self, o: &Self) -> std::cmp::Ordering {
        match (self.is_zero(), o.is_zero()) {
            (true, true) => return std::cmp::Ordering::Equal,
            (true, false) => return std::cmp::Ordering::Less,
            (false, true) => return std::cmp::Ordering::Greater,
            _ => {}
        }
        if self.e != o.e {
            return self.e.cmp(&o.e);
        }
        for i in (0..N).rev() {
            if self.m[i] != o.m[i] {
                return self.m[i].cmp(&o.m[i]);
            }
        }
        std::cmp::Ordering::Equal
    }
    pub fn lt(&self, o: &Self) -> bool {
        (*self - *o).is_neg()
    }
    pub fn is_neg(&self) -> bool {
        self.neg && !self.is_zero()
    }
    pub fn abs(&self) -> Self {
        let mut r = *self;
        r.neg = false;
        r
    }
    #[inline]
    pub fn mul_2exp(&self, k: i64) -> Self {
        let mut r = *self;
        if !r.is_zero() {
            r.e += k;
        }
        r
    }
    /// same result bit by bit as `addsub_gen`, without clearing long buffers
    #[inline]
    fn addsub(a: &Self, b: &Self, flip: bool) -> Self {
        if N == 2 {
            Self::addsub2(a, b, flip)
        } else if N <= 4 {
            Self::addsub_gen::<6>(a, b, flip)
        } else {
            Self::addsub_gen::<MX>(a, b, flip)
        }
    }
    #[inline]
    fn mul_impl(a: &Self, b: &Self) -> Self {
        if N == 2 {
            Self::mul2(a, b)
        } else if N <= 4 {
            Self::mul_gen::<8>(a, b)
        } else {
            Self::mul_gen::<{ 2 * MX }>(a, b)
        }
    }
    #[inline(always)]
    fn wide(&self) -> u128 {
        (self.m[1] as u128) << 64 | self.m[0] as u128
    }
    #[inline(always)]
    fn narrow(neg: bool, e: i64, w: u128) -> Self {
        let mut m = [0u64; N];
        m[0] = w as u64;
        m[1] = (w >> 64) as u64;
        Fp { neg, e, m }
    }
    /// two limbs only
    #[inline]
    pub fn addsub2(a: &Self, b: &Self, flip: bool) -> Self {
        let bneg = b.neg ^ flip;
        if b.is_zero() {
            return *a;
        }
        if a.is_zero() {
            return Fp { neg: bneg, e: b.e, m: b.m };
        }
        let (wa, wb) = (a.wide(), b.wide());
        let (xe, xn, x, ye, yn, y) = if a.e > b.e || (a.e == b.e && wa >= wb) { (a.e, a.neg, wa, b.e, bneg, wb) } else { (b.e, bneg, wb, a.e, a.neg, wa) };
        let d = (xe - ye) as u64;
        if d > 130 {
            return Self::narrow(xn, xe, x);
        }
        // y shifted: 128 bits and a guard limb
        let (hi, lo) = if d == 0 {
            (y, 0u64)
        } else if d < 64 {
            (y >> d, (y << (64 - d)) as u64)
        } else if d < 128 {
            (y >> d, (y >> (d - 64)) as u64)
        } else {
            (0, (y >> (d - 64)) as u64)
        };
        if xn == yn {
            let (s, c) = x.overflowing_add(hi);
            if c {
                Self::narrow(xn, xe + 1, s >> 1 | 1u128 << 127)
            } else {
                Self::narrow(xn, xe, s)
            }
        } else {
            let g = lo.wrapping_neg();
            let r = x.wrapping_sub(hi).wrapping_sub((lo != 0) as u128);
            if r == 0 {
                if g == 0 {
                    return Self::ZERO;
                }
                let z = g.leading_zeros();
                return Self::narrow(xn, xe - 128 - z as i64, ((g << z) as u128) << 64);
            }
            let l = r.leading_zeros();
            let w = if l == 0 {
                r
            } else if l < 64 {
                r << l | (g >> (64 - l)) as u128
            } else {
                r << l | (g as u128) << (l - 64)
            };
            Self::narrow(xn, xe - l as i64, w)
        }
    }
    #[inline]
    pub fn mul2(a: &Self, b: &Self) -> Self {
        if a.is_zero() || b.is_zero() {
            return Self::ZERO;
        }
        let (a0, a1, b0, b1) = (a.m[0] as u128, a.m[1] as u128, b.m[0] as u128, b.m[1] as u128);
        let (p00, p01, p10, p11) = (a0 * b0, a0 * b1, a1 * b0, a1 * b1);
        let mid = (p00 >> 64) + (p01 as u64 as u128) + (p10 as u64 as u128);
        let hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64);
        let neg = a.neg ^ b.neg;
        if hi >> 127 == 1 {
            Self::narrow(neg, a.e + b.e, hi)
        } else {
            Self::narrow(neg, a.e + b.e - 1, hi << 1 | (mid as u64 >> 63) as u128)
        }
    }
    #[inline]
    pub fn addsub_gen<const K: usize>(a: &Self, b: &Self, flip: bool) -> Self {
        if b.is_zero() {
            return *a;
        }
        if a.is_zero() {
            let mut r = *b;
            r.neg ^= flip;
            return r;
        }
        let bneg = b.neg ^ flip;
        let (x, xn, y, yn) = if a.cmp_abs(b) != std::cmp::Ordering::Less { (a, a.neg, b, bneg) } else { (b, bneg, a, a.neg) };
        let d = (x.e - y.e) as u64;
        if d > (64 * N + 2) as u64 {
            let mut r = *x;
            r.neg = xn;
            return r;
        }
        let ws = (d / 64) as usize;
        let bs = (d % 64) as u32;
        // t[0] is a guard limb, t[1..=N] line up with x.m[0..N]
        let mut t = [0u64; K];
        for i in 0..=N {
            let idx = i + ws;
            let lo = if idx >= 1 && idx <= N { y.m[idx - 1] } else { 0 };
            if bs == 0 {
                t[i] = lo;
            } else {
                let hi = if idx < N { y.m[idx] } else { 0 };
                t[i] = (lo >> bs) | (hi << (64 - bs));
            }
        }
        if xn == yn {
            let mut c = 0u64;
            let mut m = [0u64; N];
            for i in 0..N {
                let (s, c1) = x.m[i].overflowing_add(t[i + 1]);
                let (s, c2) = s.overflowing_add(c);
                m[i] = s;
                c = (c1 | c2) as u64;
            }
            let mut e = x.e;
            if c == 1 {
                for i in 0..N - 1 {
                    m[i] = (m[i] >> 1) | (m[i + 1] << 63);
                }
                m[N - 1] = (m[N - 1] >> 1) | (1u64 << 63);
                e += 1;
            }
            Fp { neg: xn, e, m }
        } else {
            let mut r = [0u64; K];
            let (s, b0) = 0u64.overflowing_sub(t[0]);
            r[0] = s;
            let mut bo = b0 as u64;
            for i in 0..N {
                let (s, b1) = x.m[i].overflowing_sub(t[i + 1]);
                let (s, b2) = s.overflowing_sub(bo);
                r[i + 1] = s;
                bo = (b1 | b2) as u64;
            }
            let mut top = N as i64;
            while top >= 0 && r[top as usize] == 0 {
                top -= 1;
            }
            if top < 0 {
                return Self::ZERO;
            }
            let top = top as usize;
            let lz = r[top].leading_zeros();
            let sh = (N - top) * 64 + lz as usize;
            let mut m = [0u64; N];
            for i in 0..N {
                // destination limb i (0..N) comes from r index i+1 - (N-top)
                let src = i as i64 + 1 - (N - top) as i64;
                let hi = if src >= 0 { r[src as usize] } else { 0 };
                let lo = if src >= 1 { r[(src - 1) as usize] } else { 0 };
                m[i] = if lz == 0 { hi } else { (hi << lz) | (lo >> (64 - lz)) };
            }
            Fp { neg: xn, e: x.e - sh as i64, m }
        }
    }
    #[inline]
    pub fn mul_gen<const K: usize>(a: &Self, b: &Self) -> Self {
        if a.is_zero() || b.is_zero() {
            return Self::ZERO;
        }
        let mut r = [0u64; K];
        let cut = if N >= 2 { N - 2 } else { 0 };
        for i in 0..N {
            let ai = a.m[i] as u128;
            let mut c = 0u64;
            let j0 = if cut > i { cut - i } else { 0 };
            for j in j0..N {
                let t = ai * (b.m[j] as u128) + (r[i + j] as u128) + (c as u128);
                r[i + j] = t as u64;
                c = (t >> 64) as u64;
            }
            r[i + N] = c;
        }
        let mut m = [0u64; N];
        let mut e = a.e + b.e;
        if r[2 * N - 1] >> 63 == 1 {
            m.copy_from_slice(&r[N..2 * N]);
        } else {
            for i in 0..N {
                m[i] = (r[N + i] << 1) | (r[N + i - 1] >> 63);
            }
            e -= 1;
        }
        Fp { neg: a.neg ^ b.neg, e, m }
    }
    pub fn mul_u64(&self, k: u64) -> Self {
        if k == 0 || self.is_zero() {
            return Self::ZERO;
        }
        let mut c = 0u64;
        let mut m = [0u64; N];
        for i in 0..N {
            let t = (self.m[i] as u128) * (k as u128) + c as u128;
            m[i] = t as u64;
            c = (t >> 64) as u64;
        }
        if c == 0 {
            return Fp { neg: self.neg, e: self.e, m };
        }
        let lz = c.leading_zeros();
        let sh = 64 - lz; // shift right by sh bits
        let mut o = [0u64; N];
        for i in 0..N {
            let hi = if i + 1 < N { m[i + 1] } else { c };
            o[i] = if sh == 64 { hi } else { (m[i] >> sh) | (hi << (64 - sh)) };
        }
        Fp { neg: self.neg, e: self.e + sh as i64, m: o }
    }
    pub fn mul_i64(&self, k: i64) -> Self {
        let mut r = self.mul_u64(k.unsigned_abs());
        if k < 0 {
            r.neg = !r.neg;
        }
        r
    }
    pub fn div_u64(&self, k: u64) -> Self {
        assert!(k != 0);
        if self.is_zero() {
            return *self;
        }
        // long division with one extra limb
        let mut q = [0u64; MX];
        let mut rem = 0u128;
        for i in (0..N).rev() {
            let cur = (rem << 64) | self.m[i] as u128;
            q[i + 1] = (cur / k as u128) as u64;
            rem = cur % k as u128;
        }
        let cur = rem << 64;
        q[0] = (cur / k as u128) as u64;
        // normalise (at most 64 bits of shift, since k < 2^64)
        let mut top = N;
        while q[top] == 0 {
            top -= 1;
        }
        let lz = q[top].leading_zeros();
        let ws = N - top;
        let mut m = [0u64; N];
        for i in 0..N {
            let src = i as i64 + 1 - ws as i64;
            let hi = if src >= 0 { q[src as usize] } else { 0 };
            let lo = if src >= 1 { q[(src - 1) as usize] } else { 0 };
            m[i] = if lz == 0 { hi } else { (hi << lz) | (lo >> (64 - lz)) };
        }
        Fp { neg: self.neg, e: self.e - (ws * 64) as i64 - lz as i64, m }
    }
    pub fn recip(&self) -> Self {
        assert!(!self.is_zero(), "division by zero");
        let mut u = *self;
        u.neg = false;
        u.e = 0; // in [1/2,1)
        let mut r = Self::from_f64(1.0 / u.to_f64());
        let two = Self::from_u64(2);
        let mut bits = 50;
        while bits < 64 * N + 8 {
            r = r * (two - u * r);
            bits *= 2;
        }
        r.e -= self.e;
        r.neg = self.neg;
        r
    }
    pub fn div(&self, o: &Self) -> Self {
        let r = o.recip();
        let q = *self * r;
        // one correction step
        q + (*self - q * *o) * r
    }
    pub fn sqrt(&self) -> Self {
        if self.is_zero() {
            return *self;
        }
        assert!(!self.neg, "sqrt of a negative number");
        let mut u = *self;
        let mut half = u.e.div_euclid(2);
        u.e = u.e.rem_euclid(2);
        if u.e == 1 {
            u.e = -1;
            half += 1;
        }
        // u in [1/4,1)
        let mut r = Self::from_f64(1.0 / u.to_f64().sqrt());
        let three = Self::from_u64(3);
        let mut bits = 50;
        while bits < 64 * N + 8 {
            r = (r * (three - u * r * r)).mul_2exp(-1);
            bits *= 2;
        }
        let s = u * r;
        let s = s + (r * (u - s * s)).mul_2exp(-1);
        s.mul_2exp(half)
    }
    pub fn powi(&self, k: i64) -> Self {
        let mut b = if k < 0 { self.recip() } else { *self };
        let mut n = k.unsigned_abs();
        let mut r = Self::one();
        while n > 0 {
            if n & 1 == 1 {
                r = r * b;
            }
            b = b * b;
            n >>= 1;
        }
        r
    }
    pub fn from_integer(x: &Integer) -> Self {
        let s = x.to_string();
        let (neg, dg) = match s.strip_prefix('-') {
            Some(t) => (true, t),
            None => (false, s.as_str()),
        };
        let b = dg.as_bytes();
        let mut r = Self::ZERO;
        let mut i = 0;
        while i < b.len() {
            let l = (b.len() - i).min(18);
            let mut v = 0u64;
            for &c in &b[i..i + l] {
                v = v * 10 + (c - b'0') as u64;
            }
            r = r.mul_u64(10u64.pow(l as u32)) + Self::from_u64(v);
            i += l;
        }
        r.neg = neg && !r.is_zero();
        r
    }
    pub fn from_rat(x: &Rational) -> Self {
        let n = Self::from_integer(x.numerator_ref());
        if x.is_integer() {
            return n;
        }
        n.div(&Self::from_integer(x.denominator_ref()))
    }
    /// scientific notation with `dig` significant digits
    pub fn to_sci(&self, dig: usize) -> String {
        if self.is_zero() {
            return "0".into();
        }
        let ten = Self::from_u64(10);
        let mut k = (self.log2() * std::f64::consts::LOG10_2).floor() as i64;
        let mut y = self.abs() * ten.powi(-k);
        let one = Self::one();
        while y.lt(&one) {
            y = y.mul_u64(10);
            k -= 1;
        }
        while !y.lt(&ten) {
            y = y.div_u64(10);
            k += 1;
        }
        // rounding
        y = y + ten.powi(1 - dig as i64).mul_2exp(-1);
        if !y.lt(&ten) {
            y = y.div_u64(10);
            k += 1;
        }
        let mut out = String::new();
        for i in 0..dig {
            let mut d = y.to_f64().floor() as i64;
            if d > 9 {
                d = 9;
            }
            let mut r = y - Self::from_i64(d);
            if r.is_neg() {
                d -= 1;
                r = r + one;
            }
            out.push((b'0' + d as u8) as char);
            if i == 0 && dig > 1 {
                out.push('.');
            }
            y = r.mul_u64(10);
        }
        format!("{}{}e{}", if self.neg { "-" } else { "" }, out, k)
    }
}

macro_rules! ops {
    ($($t:ident $f:ident $e:expr;)*) => {$(
        impl<const N: usize> $t for Fp<N> {
            type Output = Self;
            #[inline]
            fn $f(self, o: Self) -> Self { let g: fn(&Self, &Self) -> Self = $e; g(&self, &o) }
        }
    )*};
}
ops! {
    Add add |a, b| Fp::addsub(a, b, false);
    Sub sub |a, b| Fp::addsub(a, b, true);
    Mul mul |a, b| Fp::mul_impl(a, b);
}
impl<const N: usize> Neg for Fp<N> {
    type Output = Self;
    fn neg(self) -> Self {
        Fp { neg: !self.neg, e: self.e, m: self.m }
    }
}
impl<const N: usize> AddAssign for Fp<N> {
    fn add_assign(&mut self, o: Self) {
        *self = *self + o;
    }
}
impl<const N: usize> SubAssign for Fp<N> {
    fn sub_assign(&mut self, o: Self) {
        *self = *self - o;
    }
}

/// constants and elementary functions at precision N
pub struct Ctx<const N: usize> {
    pub pi: Fp<N>,
    pub ln2: Fp<N>,
    pub euler: Fp<N>,
    pub inv: Vec<Fp<N>>, // inv[k] = 1/k
    bern: Vec<Fp<N>>,    // B_{2k}
}

fn atan_inv<const N: usize>(q: u64) -> Fp<N> {
    let mut t = Fp::<N>::one().div_u64(q);
    let mut s = t;
    let mut k = 1u64;
    loop {
        t = t.div_u64(q).div_u64(q);
        t.neg = !t.neg;
        let a = t.div_u64(2 * k + 1);
        s += a;
        k += 1;
        if t.log2() < -((64 * N) as f64) - 8.0 {
            return s;
        }
    }
}

impl<const N: usize> Ctx<N> {
    pub fn new() -> Self {
        assert!(N + 2 <= MX);
        let pi = atan_inv::<N>(5).mul_u64(16) - atan_inv::<N>(239).mul_u64(4);
        // ln 2 = 18 atanh(1/26) - 2 atanh(1/4801) + 8 atanh(1/8749)
        let ath = |q: u64| {
            let mut t = Fp::<N>::one().div_u64(q);
            let mut s = t;
            let mut k = 1u64;
            loop {
                t = t.div_u64(q).div_u64(q);
                s += t.div_u64(2 * k + 1);
                k += 1;
                if t.log2() < -((64 * N) as f64) - 8.0 {
                    return s;
                }
            }
        };
        let ln2 = ath(26).mul_u64(18) - ath(4801).mul_u64(2) + ath(8749).mul_u64(8);
        let inv: Vec<_> = (0..4000u64).map(|k| if k == 0 { Fp::ZERO } else { Fp::one().div_u64(k) }).collect();
        // Bernoulli numbers from exact rationals
        let nb = 24 * N + 20;
        let mut b: Vec<Rational> = vec![Rational::one()];
        // B_m = -1/(m+1) sum_{k<m} C(m+1,k) B_k, even m only (B_1 = -1/2)
        let mut bern = vec![Fp::one()];
        for m in 1..=nb {
            let mm = 2 * m as i64;
            let mut s = Rational::from((-(mm + 1), 2)); // C(mm+1,1) B_1
            for (k, bk) in b.iter().enumerate() {
                let c = Integer::binom(mm + 1, 2 * k as i64);
                s += &(bk * &Rational::from(c));
            }
            let v = (&s / &Rational::from(mm + 1)).neg();
            bern.push(Fp::from_rat(&v));
            b.push(v);
        }
        let mut c = Ctx { pi, ln2, euler: Fp::ZERO, inv, bern };
        // -gamma = psi(n+1) - H_n
        let n = 40 * N as u64;
        let z = Fp::<N>::from_u64(n + 1);
        let iz = z.recip();
        let iz2 = iz * iz;
        let mut psi = c.ln(&z) - iz.mul_2exp(-1);
        let mut p = iz2;
        for k in 1..c.bern.len() {
            let t = c.bern[k] * p.div_u64(2 * k as u64);
            psi -= t;
            p = p * iz2;
            if t.log2() < -((64 * N) as f64) - 10.0 {
                break;
            }
        }
        let mut h = Fp::ZERO;
        for k in 1..=n {
            h += Fp::one().div_u64(k);
        }
        c.euler = h - psi;
        c
    }
    /// exp(x) - 1 for small |x| via doubling, complex-free
    pub fn exp(&self, x: &Fp<N>) -> Fp<N> {
        if x.is_zero() {
            return Fp::one();
        }
        let k = (x.to_f64() / std::f64::consts::LN_2).round();
        let k = k as i64;
        let r = *x - self.ln2.mul_i64(k);
        let s = 12 + 2 * N as i64;
        let y = r.mul_2exp(-s);
        let mut t = y;
        let mut sum = y;
        let mut j = 2;
        while !t.is_zero() && t.log2() - y.log2() > -((64 * N) as f64) - 8.0 {
            t = t * y * self.inv[j];
            sum += t;
            j += 1;
        }
        for _ in 0..s {
            sum = sum.mul_2exp(1) + sum * sum;
        }
        (sum + Fp::one()).mul_2exp(k)
    }
    pub fn ln(&self, x: &Fp<N>) -> Fp<N> {
        assert!(!x.is_zero() && !x.neg, "ln of a non-positive number");
        let mut f = *x;
        let mut ex = f.e;
        f.e = 0;
        if f.to_f64() < 0.70710678 {
            f.e = 1;
            ex -= 1;
        }
        let mut y = Fp::from_f64(f.to_f64().ln());
        let mut bits = 45;
        while bits < 64 * N + 8 {
            let ey = self.exp(&y);
            y += ((f - ey).div(&(f + ey))).mul_2exp(1);
            bits *= 3;
        }
        y + self.ln2.mul_i64(ex)
    }
    /// (cos x, sin x)
    pub fn cossin(&self, x: &Fp<N>) -> (Fp<N>, Fp<N>) {
        let hp = self.pi.mul_2exp(-1);
        let k = (x.to_f64() / std::f64::consts::FRAC_PI_2).round() as i64;
        let r = *x - hp.mul_i64(k);
        if r.is_zero() {
            return match k.rem_euclid(4) {
                0 => (Fp::one(), Fp::ZERO),
                1 => (Fp::ZERO, Fp::one()),
                2 => (-Fp::one(), Fp::ZERO),
                _ => (Fp::ZERO, -Fp::one()),
            };
        }
        let s = 10 + 2 * N as i64;
        let y = r.mul_2exp(-s);
        // e^{iy}-1 = c + i d
        let y2 = y * y;
        let mut tc = -(y2.mul_2exp(-1));
        let mut ts = y;
        let (mut c, mut d) = (tc, ts);
        let mut j = 2usize;
        loop {
            ts = -(ts * y2 * self.inv[j] * self.inv[j + 1]);
            d += ts;
            tc = -(tc * y2 * self.inv[j + 1] * self.inv[j + 2]);
            c += tc;
            j += 2;
            if ts.is_zero() || ts.log2() - y.log2() < -((64 * N) as f64) - 8.0 {
                break;
            }
        }
        for _ in 0..s {
            // (1+z)^2-1 = 2z+z^2
            let nc = c.mul_2exp(1) + c * c - d * d;
            let nd = d.mul_2exp(1) + (c * d).mul_2exp(1);
            c = nc;
            d = nd;
        }
        c = c + Fp::one();
        match k.rem_euclid(4) {
            0 => (c, d),
            1 => (-d, c),
            2 => (-c, -d),
            _ => (d, -c),
        }
    }
    pub fn atan2(&self, y: &Fp<N>, x: &Fp<N>) -> Fp<N> {
        if y.is_zero() {
            return if x.is_neg() { self.pi } else { Fp::ZERO };
        }
        if x.is_zero() {
            let h = self.pi.mul_2exp(-1);
            return if y.is_neg() { -h } else { h };
        }
        // scale to avoid f64 range problems
        let e = x.e.max(y.e);
        let xs = x.mul_2exp(-e);
        let ys = y.mul_2exp(-e);
        let (xf, yf) = (xs.to_f64(), ys.to_f64());
        let mut th = if yf.abs() < 1e-250 || xf.abs() < 1e-250 {
            // extremely thin angle: start from the ratio
            if yf.abs() < xf.abs() {
                let r = ys.div(&xs);
                if x.is_neg() {
                    r + if y.is_neg() { -self.pi } else { self.pi }
                } else {
                    r
                }
            } else {
                let h = self.pi.mul_2exp(-1);
                (if y.is_neg() { -h } else { h }) - xs.div(&ys)
            }
        } else {
            Fp::from_f64(yf.atan2(xf))
        };
        let mut bits = 45;
        while bits < 64 * N + 16 {
            let (c, s) = self.cossin(&th);
            let d = (ys * c - xs * s).div(&(xs * c + ys * s));
            let d2 = d * d;
            th += d - d * d2 * self.inv[3];
            bits *= 5;
        }
        th
    }
    /// Gamma(x) for real x that is not a non-positive integer
    pub fn gamma(&self, x: &Fp<N>) -> Fp<N> {
        let zmin = 14.0 * N as f64;
        let xf = x.to_f64();
        let sh = if xf < zmin { (zmin - xf).ceil() as u64 } else { 0 };
        let mut prod = Fp::one();
        let mut z = *x;
        for _ in 0..sh {
            prod = prod * z;
            z = z + Fp::one();
        }
        let lz = self.ln(&z);
        let half = Fp::one().mul_2exp(-1);
        let mut s = (z - half) * lz - z + (self.ln(&self.pi.mul_2exp(1))).mul_2exp(-1);
        let iz = z.recip();
        let iz2 = iz * iz;
        let mut p = iz;
        for k in 1..self.bern.len() {
            let t = self.bern[k] * p.div_u64((2 * k * (2 * k - 1)) as u64);
            s += t;
            p = p * iz2;
            if t.log2() < -((64 * N) as f64) - 4.0 {
                break;
            }
            assert!(k + 1 < self.bern.len(), "Stirling series too short");
        }
        self.exp(&s).div(&prod)
    }
    pub fn cexp(&self, z: &C<N>) -> C<N> {
        let r = self.exp(&z.re);
        let (c, s) = self.cossin(&z.im);
        C { re: r * c, im: r * s }
    }
    /// principal logarithm
    pub fn cln(&self, z: &C<N>) -> C<N> {
        let a = z.norm2();
        C { re: self.ln(&a).mul_2exp(-1), im: self.atan2(&z.im, &z.re) }
    }
    /// z^p with the principal branch, real p
    pub fn cpow(&self, z: &C<N>, p: &Fp<N>) -> C<N> {
        let l = self.cln(z);
        self.cexp(&C { re: l.re * *p, im: l.im * *p })
    }
}

#[derive(Clone, Copy, Debug)]
pub struct C<const N: usize> {
    pub re: Fp<N>,
    pub im: Fp<N>,
}
impl<const N: usize> C<N> {
    pub const ZERO: Self = C { re: Fp::ZERO, im: Fp::ZERO };
    pub fn real(x: Fp<N>) -> Self {
        C { re: x, im: Fp::ZERO }
    }
    pub fn one() -> Self {
        Self::real(Fp::one())
    }
    #[inline]
    pub fn norm2(&self) -> Fp<N> {
        self.re * self.re + self.im * self.im
    }
    pub fn log2abs(&self) -> f64 {
        let a = self.re.log2().max(self.im.log2());
        a
    }
    #[inline]
    pub fn scale(&self, r: &Fp<N>) -> Self {
        C { re: self.re * *r, im: self.im * *r }
    }
    #[inline]
    pub fn mul_u64(&self, k: u64) -> Self {
        C { re: self.re.mul_u64(k), im: self.im.mul_u64(k) }
    }
    pub fn recip(&self) -> Self {
        let n = self.norm2().recip();
        C { re: self.re * n, im: -(self.im * n) }
    }
    pub fn to_f64(&self) -> (f64, f64) {
        (self.re.to_f64(), self.im.to_f64())
    }
}
impl<const N: usize> Add for C<N> {
    type Output = Self;
    #[inline]
    fn add(self, o: Self) -> Self {
        C { re: self.re + o.re, im: self.im + o.im }
    }
}
impl<const N: usize> Sub for C<N> {
    type Output = Self;
    #[inline]
    fn sub(self, o: Self) -> Self {
        C { re: self.re - o.re, im: self.im - o.im }
    }
}
impl<const N: usize> Mul for C<N> {
    type Output = Self;
    #[inline]
    fn mul(self, o: Self) -> Self {
        C { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re }
    }
}
impl<const N: usize> Neg for C<N> {
    type Output = Self;
    fn neg(self) -> Self {
        C { re: -self.re, im: -self.im }
    }
}
impl<const N: usize> AddAssign for C<N> {
    #[inline]
    fn add_assign(&mut self, o: Self) {
        self.re += o.re;
        self.im += o.im;
    }
}
impl<const N: usize> SubAssign for C<N> {
    #[inline]
    fn sub_assign(&mut self, o: Self) {
        self.re -= o.re;
        self.im -= o.im;
    }
}
