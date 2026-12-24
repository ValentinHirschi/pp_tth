//! Fixed-size binary floating point (from the integral programs of this project), N 64-bit limbs, round to nearest. value = (-1)^neg * 0.m * 2^e.
use std::cmp::Ordering;
use std::ops::*;
pub const BUF: usize = 26; // supports N <= 12

#[derive(Clone, Copy, Debug)]
pub struct Fl<const N: usize> { pub m: [u64; N], pub e: i64, pub neg: bool }

impl<const N: usize> Fl<N> {
    pub const ZERO: Self = Fl { m: [0; N], e: 0, neg: false };
    #[inline] pub fn is_zero(&self) -> bool { self.m[N - 1] == 0 }
    pub fn one() -> Self { Self::from_i64(1) }
    pub fn from_u64(v: u64) -> Self {
        if v == 0 { return Self::ZERO; }
        let z = v.leading_zeros(); let mut m = [0; N]; m[N - 1] = v << z;
        Fl { m, e: 64 - z as i64, neg: false }
    }
    pub fn from_i64(v: i64) -> Self { let mut r = Self::from_u64(v.unsigned_abs()); r.neg = v < 0; r }
    pub fn from_f64(v: f64) -> Self {
        if v == 0.0 { return Self::ZERO; }
        assert!(v.is_finite());
        let b = v.abs().to_bits(); let ex = (b >> 52) as i64; assert!(ex > 0, "subnormal");
        let man = (b & ((1u64 << 52) - 1)) | (1u64 << 52);
        let mut m = [0; N]; m[N - 1] = man << 11;
        Fl { m, e: ex - 1022, neg: v < 0.0 }
    }
    pub fn from_f64_any(v: f64) -> Self { if v != 0.0 && v.abs() < 1e-300 { Self::ZERO } else { Self::from_f64(v) } }
    /// mantissa as f64 in [0.5,1) with sign, and exponent
    pub fn frexp(&self) -> (f64, i64) {
        if self.is_zero() { return (0.0, 0); }
        let f = self.m[N - 1] as f64 / 18446744073709551616.0;
        (if self.neg { -f } else { f }, self.e)
    }
    pub fn to_f64(&self) -> f64 {
        let (f, e) = self.frexp();
        if f == 0.0 || e < -1000 { return 0.0; }
        if e > 1000 { return if f > 0.0 { f64::INFINITY } else { f64::NEG_INFINITY }; }
        f * 2f64.powi(e as i32)
    }
    #[inline] pub fn abs(mut self) -> Self { self.neg = false; self }
    /// multiply by 2^k
    #[inline] pub fn shl(mut self, k: i64) -> Self { if !self.is_zero() { self.e += k; } self }
    pub fn cmp_abs(&self, o: &Self) -> Ordering {
        match (self.is_zero(), o.is_zero()) { (true, true) => return Ordering::Equal, (true, false) => return Ordering::Less, (false, true) => return Ordering::Greater, _ => {} }
        if self.e != o.e { return self.e.cmp(&o.e); }
        for i in (0..N).rev() { if self.m[i] != o.m[i] { return self.m[i].cmp(&o.m[i]); } }
        Ordering::Equal
    }
    pub fn cmp_val(&self, o: &Self) -> Ordering {
        let sa = if self.is_zero() { 0 } else if self.neg { -1 } else { 1 };
        let sb = if o.is_zero() { 0 } else if o.neg { -1 } else { 1 };
        if sa != sb { return sa.cmp(&sb); }
        if sa == 0 { return Ordering::Equal; }
        let c = self.cmp_abs(o); if sa < 0 { c.reverse() } else { c }
    }
    pub fn lt(&self, o: &Self) -> bool { self.cmp_val(o) == Ordering::Less }
    pub fn is_neg(&self) -> bool { self.neg && !self.is_zero() }
    /// negligible against 1
    pub fn mag0(&self) -> bool { self.is_zero() || self.e < -200 }
    pub fn is_pos(&self) -> bool { !self.neg && !self.is_zero() }
    #[inline]
    fn round_from(mut m: [u64; N], mut e: i64, neg: bool, guard: u64) -> Self {
        if guard >> 63 == 1 {
            let mut i = 0;
            loop {
                let (v, c) = m[i].overflowing_add(1); m[i] = v;
                if !c { break; }
                i += 1;
                if i == N { m[N - 1] = 1 << 63; e += 1; break; }
            }
        }
        Fl { m, e, neg }
    }
    #[inline] pub fn add_s(&self, o: &Self, flip: bool) -> Self { if N == 2 { self.add2(o, flip) } else if N <= 4 { self.add_gen::<6>(o, flip) } else if N <= 8 { self.add_gen::<10>(o, flip) } else { self.add_gen::<BUF>(o, flip) } }
    #[inline] pub fn mul_r(&self, o: &Self) -> Self { if N == 2 { self.mul2(o) } else if N <= 4 { self.mul_gen::<8>(o) } else if N <= 8 { self.mul_gen::<16>(o) } else { self.mul_gen::<BUF>(o) } }
    #[inline(always)] fn wide(&self) -> u128 { (self.m[1] as u128) << 64 | self.m[0] as u128 }
    /// two limbs from 128 bits, rounded with the guard limb
    #[inline(always)] fn narrow(w: u128, mut e: i64, neg: bool, guard: u64) -> Self {
        let (mut w, c) = w.overflowing_add((guard >> 63) as u128); if c { w = 1 << 127; e += 1; }
        let mut m = [0u64; N]; m[0] = w as u64; m[1] = (w >> 64) as u64; Fl { m, e, neg }
    }
    #[inline]
    pub fn add2(&self, o: &Self, flip: bool) -> Self {
        let oneg = o.neg ^ flip;
        if o.is_zero() { return *self; }
        if self.is_zero() { return Fl { m: o.m, e: o.e, neg: oneg }; }
        let (wa, wb) = (self.wide(), o.wide());
        let (xe, xn, x, ye, yn, y) = if self.e > o.e || (self.e == o.e && wa >= wb) { (self.e, self.neg, wa, o.e, oneg, wb) } else { (o.e, oneg, wb, self.e, self.neg, wa) };
        let d = (xe - ye) as u64;
        if d > 130 { return Self::narrow(x, xe, xn, 0); }
        let (hi, lo) = if d == 0 { (y, 0u64) } else if d < 64 { (y >> d, (y << (64 - d)) as u64) } else if d < 128 { (y >> d, (y >> (d - 64)) as u64) } else { (0, (y >> (d - 64)) as u64) };
        if xn == yn {
            let (s, c) = x.overflowing_add(hi);
            if c { Self::narrow(s >> 1 | 1 << 127, xe + 1, xn, lo >> 1 | (s as u64) << 63) } else { Self::narrow(s, xe, xn, lo) }
        } else {
            let g = lo.wrapping_neg(); let r = x.wrapping_sub(hi).wrapping_sub((lo != 0) as u128);
            if r == 0 { if g == 0 { return Self::ZERO; } let z = g.leading_zeros(); return Self::narrow(((g << z) as u128) << 64, xe - 128 - z as i64, xn, 0); }
            let l = r.leading_zeros(); let e = xe - l as i64;
            if l == 0 { Self::narrow(r, e, xn, g) } else if l < 64 { Self::narrow(r << l | (g >> (64 - l)) as u128, e, xn, g << l) } else { Self::narrow(r << l | (g as u128) << (l - 64), e, xn, 0) }
        }
    }
    #[inline]
    pub fn mul2(&self, o: &Self) -> Self {
        if self.is_zero() || o.is_zero() { return Self::ZERO; }
        let (a0, a1, b0, b1) = (self.m[0] as u128, self.m[1] as u128, o.m[0] as u128, o.m[1] as u128); let (p00, p01, p10, p11) = (a0 * b0, a0 * b1, a1 * b0, a1 * b1);
        let mid = (p00 >> 64) + (p01 as u64 as u128) + (p10 as u64 as u128); let hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64); let (lo, neg) = (mid as u64, self.neg ^ o.neg);
        if hi >> 127 == 1 { Self::narrow(hi, self.e + o.e, neg, lo) } else { Self::narrow(hi << 1 | (lo >> 63) as u128, self.e + o.e - 1, neg, lo << 1 | (p00 as u64) >> 63) }
    }
    #[inline]
    pub fn add_gen<const K: usize>(&self, o: &Self, flip: bool) -> Self {
        let oneg = o.neg ^ flip;
        if o.is_zero() { return *self; }
        if self.is_zero() { let mut r = *o; r.neg = oneg; return r; }
        let swap = self.cmp_abs(o) == Ordering::Less;
        let (a, an, b, bn) = if swap { (o, oneg, self, self.neg) } else { (self, self.neg, o, oneg) };
        let d = (a.e - b.e) as u64;
        if d > 64 * N as u64 + 2 { let mut r = *a; r.neg = an; return r; }
        // shifted b in N+1 limbs, index 0 = guard
        let ws = (d / 64) as usize; let bs = (d % 64) as u32;
        let mut t = [0u64; K];
        // source limbs with one zero guard below: src[i], i=0 guard
        let src = |i: usize| -> u64 { if i == 0 || i > N { 0 } else { b.m[i - 1] } };
        for i in 0..=N {
            let j = i + ws;
            t[i] = if bs == 0 { src(j) } else { (src(j) >> bs) | (src(j + 1) << (64 - bs)) };
        }
        let mut r = [0u64; N];
        if an == bn {
            let g = t[0]; let mut c = 0u64;
            for i in 0..N {
                let (x, c1) = a.m[i].overflowing_add(t[i + 1]); let (y, c2) = x.overflowing_add(c);
                r[i] = y; c = (c1 | c2) as u64;
            }
            if c == 1 {
                let ng = (g >> 1) | (r[0] << 63);
                for i in 0..N - 1 { r[i] = (r[i] >> 1) | (r[i + 1] << 63); }
                r[N - 1] = (r[N - 1] >> 1) | (1 << 63);
                Self::round_from(r, a.e + 1, an, ng)
            } else { Self::round_from(r, a.e, an, g) }
        } else {
            let (g, bb) = 0u64.overflowing_sub(t[0]); let mut c = bb as u64;
            for i in 0..N {
                let (x, c1) = a.m[i].overflowing_sub(t[i + 1]); let (y, c2) = x.overflowing_sub(c);
                r[i] = y; c = (c1 | c2) as u64;
            }
            // normalise
            let mut top = N as isize - 1;
            while top >= 0 && r[top as usize] == 0 { top -= 1; }
            if top < 0 {
                if g == 0 { return Self::ZERO; }
                let z = g.leading_zeros(); let mut m = [0; N]; m[N - 1] = g << z;
                return Fl { m, e: a.e - 64 * N as i64 - z as i64, neg: an };
            }
            let top = top as usize; let z = r[top].leading_zeros(); let ws = N - 1 - top;
            let mut m = [0u64; N];
            let get = |i: isize| -> u64 { if i >= 0 { r[i as usize] } else if i == -1 { g } else { 0 } };
            for i in 0..N {
                let j = i as isize - ws as isize;
                m[i] = if z == 0 { get(j) } else { (get(j) << z) | (get(j - 1) >> (64 - z)) };
            }
            let j = -1 - ws as isize;
            let ng = if z == 0 { get(j) } else { get(j) << z };
            Self::round_from(m, a.e - (ws as i64 * 64 + z as i64), an, ng)
        }
    }
    #[inline]
    pub fn mul_gen<const K: usize>(&self, o: &Self) -> Self {
        if self.is_zero() || o.is_zero() { return Self::ZERO; }
        let mut p = [0u64; K];
        for i in 0..N {
            let mut c = 0u64; let x = self.m[i];
            for j in 0..N {
                let v = x as u128 * o.m[j] as u128 + p[i + j] as u128 + c as u128;
                p[i + j] = v as u64; c = (v >> 64) as u64;
            }
            p[i + N] = c;
        }
        let mut m = [0u64; N]; let mut e = self.e + o.e; let g;
        if p[2 * N - 1] >> 63 == 1 { m.copy_from_slice(&p[N..2 * N]); g = p[N - 1]; }
        else {
            for i in 0..N { m[i] = (p[N + i] << 1) | (p[N + i - 1] >> 63); }
            g = (p[N - 1] << 1) | if N >= 2 { p[N - 2] >> 63 } else { 0 }; e -= 1;
        }
        Self::round_from(m, e, self.neg ^ o.neg, g)
    }
    pub fn mul_i(&self, k: i64) -> Self {
        if k == 0 || self.is_zero() { return Self::ZERO; }
        let u = k.unsigned_abs(); let mut c = 0u64; let mut r = [0u64; N];
        for i in 0..N { let v = self.m[i] as u128 * u as u128 + c as u128; r[i] = v as u64; c = (v >> 64) as u64; }
        let neg = self.neg ^ (k < 0);
        if c == 0 { // u==1 only gives normalised, else top may have lost the bit
            let z = r[N - 1].leading_zeros();
            if z == 0 { return Fl { m: r, e: self.e, neg }; }
            unreachable!();
        }
        let z = c.leading_zeros(); let sh = 64 - z; // shift right by sh
        let mut m = [0u64; N];
        let g = if sh == 64 { r[0] } else { r[0] << (64 - sh) };
        for i in 0..N {
            let hi = if i + 1 < N { r[i + 1] } else { c };
            m[i] = if sh == 64 { hi } else { (r[i] >> sh) | (hi << (64 - sh)) };
        }
        Self::round_from(m, self.e + sh as i64, neg, g)
    }
    pub fn div_u(&self, d: u64) -> Self {
        assert!(d != 0);
        if self.is_zero() || d == 1 { return *self; }
        let mut rem = 0u64; let mut q = [0u64; BUF]; // q[0..2] guards
        for i in (0..N).rev() { let v = ((rem as u128) << 64) | self.m[i] as u128; q[i + 2] = (v / d as u128) as u64; rem = (v % d as u128) as u64; }
        for i in (0..2).rev() { let v = (rem as u128) << 64; q[i] = (v / d as u128) as u64; rem = (v % d as u128) as u64; }
        let mut e = self.e;
        if q[N + 1] == 0 { for i in (1..N + 2).rev() { q[i] = q[i - 1]; } q[0] = 0; e -= 64; }
        let z = q[N + 1].leading_zeros();
        let mut m = [0u64; N];
        for i in 0..N { m[i] = if z == 0 { q[i + 2] } else { (q[i + 2] << z) | (q[i + 1] >> (64 - z)) }; }
        let g = if z == 0 { q[1] } else { (q[1] << z) | (q[0] >> (64 - z)) };
        Self::round_from(m, e - z as i64, self.neg, g)
    }
    pub fn div_i(&self, k: i64) -> Self { let mut r = self.div_u(k.unsigned_abs()); r.neg ^= k < 0; r }
    pub fn recip(&self) -> Self {
        assert!(!self.is_zero(), "division by zero");
        let (f, e) = self.frexp();
        let mut a = *self; a.e = 0;
        let mut r = Self::from_f64(1.0 / f); let one = Self::one();
        let mut bits = 50usize;
        while bits < 64 * N + 8 { let t = one - a * r; r = r + r * t; bits *= 2; }
        r.e -= e; r
    }
    pub fn sqrt(&self) -> Self {
        if self.is_zero() { return *self; }
        assert!(!self.neg, "sqrt of negative");
        let e = self.e; let odd = e.rem_euclid(2); let mut a = *self; a.e = odd;
        let mut r = Self::from_f64(1.0 / a.to_f64().sqrt()); let one = Self::one();
        let mut bits = 50usize;
        while bits < 64 * N + 8 { let t = one - a * r * r; r = r + (r * t).shl(-1); bits *= 2; }
        let mut s = a * r; s = s + ((a - s * s) * r).shl(-1);
        s.shl((e - odd) / 2)
    }
    pub fn eps() -> Self { Self::one().shl(-(64 * N as i64)) }
    pub fn floor_i64(&self) -> i64 { let f = self.to_f64(); assert!(f.abs() < 9e15); let mut k = f.floor() as i64; loop { let d = *self - Self::from_i64(k); if d.is_neg() { k -= 1; } else if !(d - Self::one()).is_neg() { k += 1; } else { return k; } } }
    /// decimal scientific string with nd significant digits
    pub fn sci(&self, nd: usize) -> String {
        if self.is_zero() { return format!("{}e+0", "0"); }
        let mut x10 = ((self.e as f64 - 1.0 + (self.frexp().0.abs() * 2.0).log2()) * std::f64::consts::LOG10_2).floor() as i64;
        for _ in 0..3 {
            let mut v = self.abs() * Self::pow10(nd as i64 - 1 - x10);
            v = v + Self::from_f64(0.5);
            let ds = v.trunc_digits();
            if ds.len() == nd + 1 { x10 += 1; continue; }
            if ds.len() == nd - 1 { x10 -= 1; continue; }
            assert_eq!(ds.len(), nd);
            let s = if self.neg { "-" } else { "" };
            return if nd > 1 { format!("{}{}.{}e{:+}", s, &ds[..1], &ds[1..], x10) } else { format!("{}{}e{:+}", s, ds, x10) };
        }
        panic!("sci")
    }
    pub fn pow10(k: i64) -> Self {
        let mut r = Self::one(); let mut b = Self::from_i64(10); let mut n = k.unsigned_abs();
        while n > 0 { if n & 1 == 1 { r = r * b; } b = b * b; n >>= 1; }
        if k < 0 { r.recip() } else { r }
    }
    fn trunc_digits(&self) -> String {
        if self.is_zero() || self.e <= 0 { return "0".into(); }
        let e = self.e as usize; assert!(e <= 64 * N, "too many digits");
        let sh = 64 * N - e; let ws = sh / 64; let bs = (sh % 64) as u32; let mut m = vec![0u64; N];
        for i in 0..N { let g = |j: usize| if j < N { self.m[j] } else { 0 }; m[i] = if bs == 0 { g(i + ws) } else { (g(i + ws) >> bs) | (g(i + ws + 1) << (64 - bs)) }; }
        let mut parts = vec![]; const D: u64 = 10_000_000_000_000_000_000;
        while m.iter().any(|&x| x != 0) { let mut r = 0u64; for i in (0..N).rev() { let v = ((r as u128) << 64) | m[i] as u128; m[i] = (v / D as u128) as u64; r = (v % D as u128) as u64; } parts.push(r); }
        let mut s = format!("{}", parts.last().unwrap()); for p in parts.iter().rev().skip(1) { s += &format!("{:019}", p); } s
    }
    pub fn parse(s: &str) -> Self {
        let s = s.trim(); let (man, ex) = match s.find(|c| c == 'e' || c == 'E') { Some(i) => (&s[..i], s[i + 1..].parse::<i64>().unwrap()), None => (s, 0) };
        let neg = man.starts_with('-'); let man = man.trim_start_matches(|c| c == '-' || c == '+');
        let mut v = Self::ZERO; let mut dec = 0i64; let mut seen = false;
        for c in man.chars() { if c == '.' { seen = true; continue; } let d = c.to_digit(10).expect("digit") as i64; v = v.mul_i(10) + Self::from_i64(d); if seen { dec += 1; } }
        let mut r = v * Self::pow10(ex - dec); r.neg = neg && !r.is_zero(); r
    }
    /// convert to another limb count (rounds down in precision by truncation of low limbs)
    pub fn cast<const M: usize>(&self) -> Fl<M> {
        if self.is_zero() { return Fl::<M>::ZERO; }
        let mut m = [0u64; M]; let k = N.min(M); for i in 0..k { m[M - 1 - i] = self.m[N - 1 - i]; }
        Fl { m, e: self.e, neg: self.neg }
    }
    /// The same, rounded to nearest.
    pub fn round<const M: usize>(&self) -> Fl<M> {
        let r = self.cast::<M>();
        if self.is_zero() || M >= N { r } else { Fl::<M>::round_from(r.m, r.e, r.neg, self.m[N - 1 - M]) }
    }
    /// The integer part as decimal digits.
    pub fn integer_digits(&self) -> String { self.trunc_digits() }
}
impl<const N: usize> Add for Fl<N> { type Output = Self; #[inline] fn add(self, o: Self) -> Self { self.add_s(&o, false) } }
impl<const N: usize> Sub for Fl<N> { type Output = Self; #[inline] fn sub(self, o: Self) -> Self { self.add_s(&o, true) } }
impl<const N: usize> Mul for Fl<N> { type Output = Self; #[inline] fn mul(self, o: Self) -> Self { self.mul_r(&o) } }
impl<const N: usize> Div for Fl<N> { type Output = Self; fn div(self, o: Self) -> Self { let r = o.recip(); let q = self * r; q + (self - q * o) * r } }
impl<const N: usize> Neg for Fl<N> { type Output = Self; #[inline] fn neg(mut self) -> Self { if !self.is_zero() { self.neg = !self.neg; } self } }
impl<const N: usize> AddAssign for Fl<N> { #[inline] fn add_assign(&mut self, o: Self) { *self = *self + o; } }
impl<const N: usize> SubAssign for Fl<N> { #[inline] fn sub_assign(&mut self, o: Self) { *self = *self - o; } }
impl<const N: usize> MulAssign for Fl<N> { #[inline] fn mul_assign(&mut self, o: Self) { *self = *self * o; } }

