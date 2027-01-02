//! Numbers for the elimination, eight lanes side by side: sums of two to five doubles,
//! and integers modulo a prime of 50 bits for the recording.
//!
//! The arithmetic is written once for registers `S`: AVX-512, a pair of AVX2 registers, or
//! plain arrays.
use rug::{Float, Integer, Rational};

pub const LANES: usize = 8;
pub type Lanes = [f64; LANES];

/// Registers that hold eight doubles. The methods may be called only where the instructions
/// exist: inside a function compiled for them, which `replay` chooses at run time.
pub trait Simd: Copy {
    fn load(x: &Lanes) -> Self;
    fn store(self, x: &mut Lanes);
    fn splat(x: f64) -> Self;
    fn plus(self, b: Self) -> Self;
    fn minus(self, b: Self) -> Self;
    fn mul(self, b: Self) -> Self;
    fn over(self, b: Self) -> Self;
    /// `self b + c`, rounded once
    fn mul_plus(self, b: Self, c: Self) -> Self;
    /// `self b - c`, rounded once
    fn mul_minus(self, b: Self, c: Self) -> Self;
    /// Nearest integer.
    fn nearest(self) -> Self;
}

#[derive(Clone, Copy)]
pub struct Plain(Lanes);
impl Plain {
    #[inline(always)]
    fn map(self, b: Self, f: impl Fn(f64, f64) -> f64) -> Self {
        Self(std::array::from_fn(|i| f(self.0[i], b.0[i])))
    }
}
impl Simd for Plain {
    #[inline(always)]
    fn load(x: &Lanes) -> Self {
        Self(*x)
    }
    #[inline(always)]
    fn store(self, x: &mut Lanes) {
        *x = self.0
    }
    #[inline(always)]
    fn splat(x: f64) -> Self {
        Self([x; LANES])
    }
    #[inline(always)]
    fn plus(self, b: Self) -> Self {
        self.map(b, |x, y| x + y)
    }
    #[inline(always)]
    fn minus(self, b: Self) -> Self {
        self.map(b, |x, y| x - y)
    }
    #[inline(always)]
    fn mul(self, b: Self) -> Self {
        self.map(b, |x, y| x * y)
    }
    #[inline(always)]
    fn over(self, b: Self) -> Self {
        self.map(b, |x, y| x / y)
    }
    #[inline(always)]
    fn mul_plus(self, b: Self, c: Self) -> Self {
        Self(std::array::from_fn(|i| self.0[i].mul_add(b.0[i], c.0[i])))
    }
    #[inline(always)]
    fn mul_minus(self, b: Self, c: Self) -> Self {
        Self(std::array::from_fn(|i| self.0[i].mul_add(b.0[i], -c.0[i])))
    }
    #[inline(always)]
    fn nearest(self) -> Self {
        Self(self.0.map(f64::round_ties_even))
    }
}

#[cfg(target_arch = "x86_64")]
mod x86 {
    use super::{Lanes, Simd};
    use std::arch::x86_64::*;
    const NEAREST: i32 = _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC;

    #[derive(Clone, Copy)]
    pub struct Avx512(__m512d);
    // SAFETY, for both types: see the trait. Loads and stores have no alignment condition.
    impl Simd for Avx512 {
        #[inline(always)]
        fn load(x: &Lanes) -> Self {
            Self(unsafe { _mm512_loadu_pd(x.as_ptr()) })
        }
        #[inline(always)]
        fn store(self, x: &mut Lanes) {
            unsafe { _mm512_storeu_pd(x.as_mut_ptr(), self.0) }
        }
        #[inline(always)]
        fn splat(x: f64) -> Self {
            Self(unsafe { _mm512_set1_pd(x) })
        }
        #[inline(always)]
        fn plus(self, b: Self) -> Self {
            Self(unsafe { _mm512_add_pd(self.0, b.0) })
        }
        #[inline(always)]
        fn minus(self, b: Self) -> Self {
            Self(unsafe { _mm512_sub_pd(self.0, b.0) })
        }
        #[inline(always)]
        fn mul(self, b: Self) -> Self {
            Self(unsafe { _mm512_mul_pd(self.0, b.0) })
        }
        #[inline(always)]
        fn over(self, b: Self) -> Self {
            Self(unsafe { _mm512_div_pd(self.0, b.0) })
        }
        #[inline(always)]
        fn mul_plus(self, b: Self, c: Self) -> Self {
            Self(unsafe { _mm512_fmadd_pd(self.0, b.0, c.0) })
        }
        #[inline(always)]
        fn mul_minus(self, b: Self, c: Self) -> Self {
            Self(unsafe { _mm512_fmsub_pd(self.0, b.0, c.0) })
        }
        #[inline(always)]
        fn nearest(self) -> Self {
            Self(unsafe { _mm512_roundscale_pd::<0>(self.0) })
        }
    }

    #[derive(Clone, Copy)]
    pub struct Avx2([__m256d; 2]);
    impl Simd for Avx2 {
        #[inline(always)]
        fn load(x: &Lanes) -> Self {
            Self(unsafe { [_mm256_loadu_pd(x.as_ptr()), _mm256_loadu_pd(x.as_ptr().add(4))] })
        }
        #[inline(always)]
        fn store(self, x: &mut Lanes) {
            unsafe {
                _mm256_storeu_pd(x.as_mut_ptr(), self.0[0]);
                _mm256_storeu_pd(x.as_mut_ptr().add(4), self.0[1]);
            }
        }
        #[inline(always)]
        fn splat(x: f64) -> Self {
            Self([unsafe { _mm256_set1_pd(x) }; 2])
        }
        #[inline(always)]
        fn plus(self, b: Self) -> Self {
            Self(unsafe { [_mm256_add_pd(self.0[0], b.0[0]), _mm256_add_pd(self.0[1], b.0[1])] })
        }
        #[inline(always)]
        fn minus(self, b: Self) -> Self {
            Self(unsafe { [_mm256_sub_pd(self.0[0], b.0[0]), _mm256_sub_pd(self.0[1], b.0[1])] })
        }
        #[inline(always)]
        fn mul(self, b: Self) -> Self {
            Self(unsafe { [_mm256_mul_pd(self.0[0], b.0[0]), _mm256_mul_pd(self.0[1], b.0[1])] })
        }
        #[inline(always)]
        fn over(self, b: Self) -> Self {
            Self(unsafe { [_mm256_div_pd(self.0[0], b.0[0]), _mm256_div_pd(self.0[1], b.0[1])] })
        }
        #[inline(always)]
        fn mul_plus(self, b: Self, c: Self) -> Self {
            let (a, b, c) = (self.0, b.0, c.0);
            Self(unsafe { [_mm256_fmadd_pd(a[0], b[0], c[0]), _mm256_fmadd_pd(a[1], b[1], c[1])] })
        }
        #[inline(always)]
        fn mul_minus(self, b: Self, c: Self) -> Self {
            let (a, b, c) = (self.0, b.0, c.0);
            Self(unsafe { [_mm256_fmsub_pd(a[0], b[0], c[0]), _mm256_fmsub_pd(a[1], b[1], c[1])] })
        }
        #[inline(always)]
        fn nearest(self) -> Self {
            Self(unsafe { [_mm256_round_pd::<NEAREST>(self.0[0]), _mm256_round_pd::<NEAREST>(self.0[1])] })
        }
    }
}
#[cfg(target_arch = "x86_64")]
pub use x86::{Avx2, Avx512};

/// Sum and its rounding error.
#[inline(always)]
fn two_sum<S: Simd>(a: S, b: S) -> (S, S) {
    let s = a.plus(b);
    let t = s.minus(a);
    (s, a.minus(s.minus(t)).plus(b.minus(t)))
}
/// Product and its rounding error.
#[inline(always)]
fn two_product<S: Simd>(a: S, b: S) -> (S, S) {
    let p = a.mul(b);
    (p, a.mul_minus(b, p))
}

/// A number with eight lanes in memory, and its arithmetic in registers.
pub trait Number: Copy + Send + Sync + 'static {
    /// Good bits of a normalised number.
    const BITS: u32;
    const EXACT: bool = false;
    type In<S: Simd>: Copy;
    fn zero() -> Self;
    fn load<S: Simd>(&self) -> Self::In<S>;
    fn store<S: Simd>(&mut self, x: Self::In<S>);
    /// `y + a b`; the result may be used as a factor only after `normal`.
    fn add_product<S: Simd>(y: Self::In<S>, a: Self::In<S>, b: Self::In<S>) -> Self::In<S>;
    fn add<S: Simd>(y: Self::In<S>, a: Self::In<S>) -> Self::In<S>;
    fn normal<S: Simd>(x: Self::In<S>) -> Self::In<S>;
    fn negative<S: Simd>(x: Self::In<S>) -> Self::In<S>;
    /// Inverse of a normalised number.
    fn inverse<S: Simd>(x: Self::In<S>) -> Self::In<S>;
    /// Zero in all lanes. Has a meaning for exact numbers only.
    fn is_zero(&self) -> bool;
    /// Finite and not zero in every lane.
    fn can_divide(&self) -> bool;
    fn from_rationals(x: &[Rational]) -> Self;
    fn float(&self, lane: usize) -> Float;
}

/// `y + a b` for more than four doubles: place by place, every rounding error goes to the next
/// place.
#[inline(always)]
fn add_product_long<S: Simd, const K: usize>(mut y: [S; K], a: [S; K], b: [S; K]) -> [S; K] {
    let mut carried = [S::splat(0.0); 32];
    let mut count = 0;
    for k in 0..K - 1 {
        let mut next = carried;
        let mut t = y[k];
        for i in 0..count {
            (t, next[i]) = two_sum(t, carried[i]);
        }
        for i in 0..k + 1 {
            let (p, e) = two_product(a[i], b[k - i]);
            (t, next[count]) = two_sum(t, p);
            next[count + 1] = e;
            count += 2;
        }
        y[k] = t;
        carried = next;
    }
    let mut last = y[K - 1];
    for i in 0..count {
        last = last.plus(carried[i]);
    }
    for i in 0..K {
        last = a[i].mul_plus(b[K - 1 - i], last);
    }
    y[K - 1] = last;
    y
}

/// An unevaluated sum of `K` doubles.
#[derive(Clone, Copy)]
#[repr(C, align(64))]
pub struct Wide<const K: usize>(pub [Lanes; K]);

impl<const K: usize> Number for Wide<K> {
    const BITS: u32 = 53 * K as u32 - 2;
    type In<S: Simd> = [S; K];
    #[inline(always)]
    fn zero() -> Self {
        Self([[0.0; LANES]; K])
    }
    #[inline(always)]
    fn load<S: Simd>(&self) -> [S; K] {
        // No closures here and below: they would not be compiled for the instructions of `S`.
        let mut x = [S::load(&self.0[0]); K];
        for k in 1..K {
            x[k] = S::load(&self.0[k]);
        }
        x
    }
    #[inline(always)]
    fn store<S: Simd>(&mut self, x: [S; K]) {
        for k in 0..K {
            x[k].store(&mut self.0[k]);
        }
    }
    /// Every rounding error above the last double is kept in the next one, so that the
    /// error of a long sum is about `2^-53K` of its largest term.
    #[inline(always)]
    fn add_product<S: Simd>(mut y: [S; K], a: [S; K], b: [S; K]) -> [S; K] {
        if K > 4 {
            return add_product_long(y, a, b);
        }
        let (p, e) = two_product(a[0], b[0]);
        let (s, r) = two_sum(y[0], p);
        y[0] = s;
        if K == 2 {
            let e = a[1].mul_plus(b[0], a[0].mul_plus(b[1], e));
            y[1] = y[1].plus(r.plus(e));
            return y;
        }
        let (p1, e1) = two_product(a[0], b[1]);
        let (p2, e2) = two_product(a[1], b[0]);
        let (s, r1) = two_sum(r, e);
        let (s, r2) = two_sum(s, p1);
        let (s, r3) = two_sum(s, p2);
        let (s, r4) = two_sum(y[1], s);
        y[1] = s;
        if K == 3 {
            let l = a[2].mul_plus(b[0], a[1].mul_plus(b[1], a[0].mul_plus(b[2], e1)));
            y[2] = y[2].plus(r1.plus(r2).plus(r3.plus(r4)).plus(l.plus(e2)));
            return y;
        }
        let (q1, f1) = two_product(a[0], b[2]);
        let (q2, f2) = two_product(a[1], b[1]);
        let (q3, f3) = two_product(a[2], b[0]);
        let mut l = a[1].mul_plus(b[2], a[0].mul_plus(b[3], f1));
        l = a[3].mul_plus(b[0], a[2].mul_plus(b[1], l));
        l = l.plus(f2.plus(f3));
        let mut t = y[2];
        for x in [r1, r2, r3, r4, e1, e2, q1, q2, q3] {
            let (s, e) = two_sum(t, x);
            t = s;
            l = l.plus(e);
        }
        y[2] = t;
        y[3] = y[3].plus(l);
        y
    }
    #[inline(always)]
    fn add<S: Simd>(mut y: [S; K], mut a: [S; K]) -> [S; K] {
        if K > 4 {
            for k in 0..K {
                let mut rest = a[k];
                for j in k..K {
                    (y[j], rest) = two_sum(y[j], rest);
                }
            }
            return y;
        }
        for k in 0..K {
            let (s, r) = two_sum(y[k], a[k]);
            y[k] = s;
            if k + 1 < K {
                let (s, r) = two_sum(a[k + 1], r);
                a[k + 1] = s;
                if k + 2 < K {
                    a[k + 2] = a[k + 2].plus(r);
                }
            }
        }
        y
    }
    #[inline(always)]
    fn normal<S: Simd>(mut p: [S; K]) -> [S; K] {
        for _ in 1..K {
            for j in (0..K - 1).rev() {
                (p[j], p[j + 1]) = two_sum(p[j], p[j + 1]);
            }
        }
        for j in 0..K - 1 {
            (p[j], p[j + 1]) = two_sum(p[j], p[j + 1]);
        }
        p
    }
    #[inline(always)]
    fn negative<S: Simd>(mut x: [S; K]) -> [S; K] {
        for k in 0..K {
            x[k] = S::splat(0.0).minus(x[k]);
        }
        x
    }
    #[inline(always)]
    fn inverse<S: Simd>(a: [S; K]) -> [S; K] {
        let mut one = [S::splat(0.0); K];
        let mut x = one;
        one[0] = S::splat(1.0);
        x[0] = one[0].over(a[0]);
        let minus = Self::negative(a);
        for _ in 0..if K > 4 { 3 } else { 2 } {
            let rest = Self::normal(Self::add_product(one, minus, x));
            x = Self::normal(Self::add_product(x, rest, x));
        }
        x
    }
    fn is_zero(&self) -> bool {
        self.0[0] == [0.0; LANES]
    }
    fn can_divide(&self) -> bool {
        // The first double alone may have cancelled to zero, with the number in the others.
        Self::normal::<Plain>(self.load())[0].0.iter().all(|x| x.is_finite() && *x != 0.0)
    }
    fn from_rationals(x: &[Rational]) -> Self {
        let mut o = Self::zero();
        for lane in 0..LANES {
            let mut rest = Float::with_val(Self::BITS + 64, &x[lane % x.len()]);
            for p in &mut o.0 {
                p[lane] = rest.to_f64();
                rest -= p[lane];
            }
        }
        o
    }
    fn float(&self, lane: usize) -> Float {
        let mut sum = Float::new(Self::BITS + 64);
        for p in &self.0 {
            sum += p[lane];
        }
        sum
    }
}

/// Integers modulo `P < 2^50`, kept in doubles between `-P` and `P`.
#[derive(Clone, Copy)]
#[repr(C, align(64))]
pub struct Modular<const P: u64>(pub Lanes);

impl<const P: u64> Modular<P> {
    const PRIME: f64 = P as f64;
    const INVERSE: f64 = 1.0 / P as f64;
    /// `h + low - q P` with the integer `q` nearest to `h/P`
    #[inline(always)]
    fn reduce<S: Simd>(h: S) -> S {
        let q = h.mul(S::splat(Self::INVERSE)).nearest();
        h.minus(q.mul(S::splat(Self::PRIME)))
    }
    #[inline(always)]
    fn product<S: Simd>(a: S, b: S) -> S {
        let (h, low) = two_product(a, b);
        let q = h.mul(S::splat(Self::INVERSE)).nearest();
        S::splat(0.0).minus(q.mul_minus(S::splat(Self::PRIME), h)).plus(low)
    }
    /// The residue `0..P` of a lane.
    pub fn residue(&self, lane: usize) -> u64 {
        let x = self.0[lane] % Self::PRIME;
        (if x < 0.0 { x + Self::PRIME } else { x }) as u64
    }
}

impl<const P: u64> Number for Modular<P> {
    const BITS: u32 = 0;
    const EXACT: bool = true;
    type In<S: Simd> = S;
    #[inline(always)]
    fn zero() -> Self {
        Self([0.0; LANES])
    }
    #[inline(always)]
    fn load<S: Simd>(&self) -> S {
        S::load(&self.0)
    }
    #[inline(always)]
    fn store<S: Simd>(&mut self, x: S) {
        x.store(&mut self.0)
    }
    #[inline(always)]
    fn add_product<S: Simd>(y: S, a: S, b: S) -> S {
        // `q P` is exact: q is -2..2.
        Self::reduce(y.plus(Self::product(a, b)))
    }
    #[inline(always)]
    fn add<S: Simd>(y: S, a: S) -> S {
        Self::reduce(y.plus(a))
    }
    #[inline(always)]
    fn normal<S: Simd>(x: S) -> S {
        x
    }
    #[inline(always)]
    fn negative<S: Simd>(x: S) -> S {
        S::splat(0.0).minus(x)
    }
    #[inline(always)]
    fn inverse<S: Simd>(mut base: S) -> S {
        // Fermat: x^(P-2).
        let mut out = S::splat(1.0);
        let mut e = P - 2;
        while e > 0 {
            if e & 1 == 1 {
                out = Self::reduce(Self::product(out, base));
            }
            base = Self::reduce(Self::product(base, base));
            e >>= 1;
        }
        out
    }
    fn is_zero(&self) -> bool {
        (0..LANES).all(|i| self.residue(i) == 0)
    }
    fn can_divide(&self) -> bool {
        (0..LANES).all(|i| self.residue(i) != 0)
    }
    fn from_rationals(x: &[Rational]) -> Self {
        let mut o = Self::zero();
        let prime = Integer::from(P);
        for lane in 0..LANES {
            let q = &x[lane % x.len()];
            let below = Integer::from(q.denom().invert_ref(&prime).expect("no multiple of the prime"));
            let value = (below * q.numer()) % &prime;
            o.0[lane] = value.to_f64();
        }
        o
    }
    fn float(&self, lane: usize) -> Float {
        Float::with_val(64, self.residue(lane))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample(seed: u64) -> Vec<Rational> {
        let digits = |i: u64| Integer::from(Integer::u_pow_u(7 + 2 * seed as u32, 90 + i as u32)) + 1;
        (0..LANES as u64).map(|i| Rational::from((digits(i), digits(i + 9))) - (i % 2) as u32).collect()
    }

    /// `c + a b`, the inverse of `a` and the sum `a + b` against exact numbers.
    fn compare<const K: usize>() {
        let (a, b, c) = (sample(1), sample(2), sample(3));
        let [x, y, z] = [&a, &b, &c].map(|v| Wide::<K>::from_rationals(v).load::<Plain>());
        let normal = |v| Wide::<K>::normal::<Plain>(v);
        let results = [
            normal(Wide::<K>::add_product(z, x, y)),
            Wide::<K>::inverse::<Plain>(x),
            normal(Wide::<K>::add::<Plain>(x, y)),
        ];
        for lane in 0..LANES {
            let (a, b, c) = (&a[lane], &b[lane], &c[lane]);
            let exact = [Rational::from(a * b) + c, a.clone().recip(), Rational::from(a + b)];
            // Relative to the largest term: some of the sums cancel.
            let size = |x: &Rational| x.to_f64().abs();
            let sizes = [size(&exact[0]).max(size(c)), size(&exact[1]), size(a).max(size(b))];
            for ((result, exact), size) in results.iter().zip(exact).zip(sizes) {
                let mut found = Wide::<K>::zero();
                found.store(*result);
                let error = (found.float(lane) - &exact).to_f64().abs() / size;
                assert!(error < 2f64.powi(6 - Wide::<K>::BITS as i32), "{K} doubles: {error:e}");
            }
        }
    }

    #[test]
    fn arithmetic_has_the_stated_bits() {
        compare::<2>();
        compare::<3>();
        compare::<4>();
        compare::<5>();
    }

    fn steps<S: Simd, T: Number>(x: &[T; 3]) -> [T; 3] {
        let [a, b, c] = [x[0].load::<S>(), x[1].load::<S>(), x[2].load::<S>()];
        let mut out = [T::zero(); 3];
        out[0].store::<S>(T::normal::<S>(T::add_product::<S>(c, a, b)));
        out[1].store::<S>(T::inverse::<S>(a));
        out[2].store::<S>(T::normal::<S>(T::add::<S>(T::negative::<S>(a), b)));
        out
    }
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,fma")]
    fn steps_avx2<T: Number>(x: &[T; 3]) -> [T; 3] {
        steps::<Avx2, T>(x)
    }
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx512f,fma")]
    fn steps_avx512<T: Number>(x: &[T; 3]) -> [T; 3] {
        steps::<Avx512, T>(x)
    }

    #[test]
    #[cfg(target_arch = "x86_64")]
    fn all_registers_give_the_same_bits() {
        fn compare<T: Number>(bits: impl Fn(&T) -> Vec<u64>) {
            let x = [1, 2, 3].map(|n| T::from_rationals(&sample(n)));
            let all = |y: [T; 3]| y.iter().flat_map(&bits).collect::<Vec<_>>();
            let plain = all(steps::<Plain, T>(&x));
            // SAFETY: only where the instructions exist.
            if is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma") {
                assert!(plain == all(unsafe { steps_avx2(&x) }));
            }
            if is_x86_feature_detected!("avx512f") && is_x86_feature_detected!("fma") {
                assert!(plain == all(unsafe { steps_avx512(&x) }));
            }
        }
        fn bits<const K: usize>(x: &Wide<K>) -> Vec<u64> {
            x.0.iter().flatten().map(|y| y.to_bits()).collect()
        }
        compare(bits::<2>);
        compare(bits::<3>);
        compare(bits::<4>);
        compare(bits::<5>);
        compare(|x: &Modular<1125899906842597>| (0..LANES).map(|i| x.residue(i)).collect());
    }
}
