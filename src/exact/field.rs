//! Scalar rings for exact numerator construction.
//!
//! `Fp2` is the field F_p(i) = F_p[x]/(x²+1) for a prime p ≡ 11 (mod 12).
//! Then −1 is a non-residue (so x²+1 is irreducible and complex conjugation
//! is the Frobenius map), and 3 is a residue (so the Gell-Mann generator
//! T⁸ = diag(1,1,−2)/(2√3) has an image in F_p). Every element of F_p has a
//! square root in F_p(i). Rational real and imaginary parts are read off in
//! the basis {1, i} and reconstructed over several primes.
//!
//! `HighPrecision` is a 320-bit complex ring used only to convert binary64
//! fitted coefficients without adding conversion error of its own.

use rug::{
    Complex, Float, Integer, Rational,
    ops::{Pow, RemRounding},
};
use std::fmt::Debug;
use symbolica::domains::{
    Field as _, Ring as _, RingOps as _,
    finite_field::{FiniteFieldCore, FiniteFieldElement, Zp64},
};

/// The operations the exact construction needs. Elements are values; the
/// ring object carries the modulus or the working precision.
pub trait Ring: Sync + Send {
    type E: Clone + PartialEq + Debug + Send + Sync;
    fn zero(&self) -> Self::E;
    fn one(&self) -> Self::E;
    fn add(&self, a: &Self::E, b: &Self::E) -> Self::E;
    fn sub(&self, a: &Self::E, b: &Self::E) -> Self::E;
    fn mul(&self, a: &Self::E, b: &Self::E) -> Self::E;
    fn neg(&self, a: &Self::E) -> Self::E;
    fn inv(&self, a: &Self::E) -> Result<Self::E, String>;
    fn is_zero(&self, a: &Self::E) -> bool;
    /// Image of a Gaussian rational re + i·im.
    fn gauss(&self, re: &Rational, im: &Rational) -> Result<Self::E, String>;
    /// A square root of an element with zero imaginary part.
    fn sqrt_real(&self, a: &Self::E) -> Result<Self::E, String>;

    fn int(&self, n: i64) -> Self::E {
        self.gauss(&Rational::from(n), &Rational::new())
            .expect("integers have an image in every ring used here")
    }
    fn rational(&self, q: &Rational) -> Result<Self::E, String> {
        self.gauss(q, &Rational::new())
    }
    fn imaginary_unit(&self) -> Self::E {
        self.gauss(&Rational::new(), &Rational::from(1))
            .expect("i has an image")
    }
    fn mul_add(&self, acc: &Self::E, a: &Self::E, b: &Self::E) -> Self::E {
        self.add(acc, &self.mul(a, b))
    }
    fn div(&self, a: &Self::E, b: &Self::E) -> Result<Self::E, String> {
        Ok(self.mul(a, &self.inv(b)?))
    }
    fn pow(&self, a: &Self::E, n: u32) -> Self::E {
        let mut out = self.one();
        for _ in 0..n {
            out = self.mul(&out, a);
        }
        out
    }
    fn scale_i64(&self, a: &Self::E, n: i64) -> Self::E {
        self.mul(a, &self.int(n))
    }
}

/// An element a + b·i of F_p(i), both parts in Montgomery form.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug, Default)]
pub struct Fp2 {
    pub re: u64,
    pub im: u64,
}

#[derive(Clone, Debug)]
pub struct Fp2Ring {
    field: Zp64,
    p: u64,
}

trait Raw {
    fn raw(self) -> u64;
}

impl Raw for FiniteFieldElement<u64> {
    #[inline(always)]
    fn raw(self) -> u64 {
        *self.inner()
    }
}

fn mod_prime(q: &Integer, p: u64) -> u64 {
    let r = Integer::from(q % p);
    let r = if r < 0 { r + p } else { r };
    r.to_u64().expect("residue fits in u64")
}

impl Fp2Ring {
    pub fn new(p: u64) -> Result<Self, String> {
        if p % 12 != 11 || !is_prime(p) || p >= 1 << 62 {
            return Err(format!("{p} is not a prime below 2^62 congruent to 11 mod 12"));
        }
        Ok(Self {
            field: Zp64::new(p),
            p,
        })
    }

    pub fn prime(&self) -> u64 {
        self.p
    }

    #[inline(always)]
    fn e(&self, x: u64) -> FiniteFieldElement<u64> {
        FiniteFieldElement::from_inner(x)
    }

    /// Canonical residues (re, im) in 0..p.
    pub fn residues(&self, a: &Fp2) -> (u64, u64) {
        (
            self.field.from_element(&self.e(a.re)),
            self.field.from_element(&self.e(a.im)),
        )
    }

    pub fn from_residues(&self, re: u64, im: u64) -> Fp2 {
        Fp2 {
            re: self.field.to_element(re % self.p).raw(),
            im: self.field.to_element(im % self.p).raw(),
        }
    }

    fn base_pow(&self, a: u64, e: u64) -> u64 {
        self.field.pow(&self.e(a), e).raw()
    }
}

impl Ring for Fp2Ring {
    type E = Fp2;
    #[inline(always)]
    fn zero(&self) -> Fp2 {
        Fp2 { re: 0, im: 0 }
    }
    #[inline(always)]
    fn one(&self) -> Fp2 {
        Fp2 {
            re: self.field.one().raw(),
            im: 0,
        }
    }
    #[inline(always)]
    fn add(&self, a: &Fp2, b: &Fp2) -> Fp2 {
        Fp2 {
            re: self.field.add(self.e(a.re), self.e(b.re)).raw(),
            im: self.field.add(self.e(a.im), self.e(b.im)).raw(),
        }
    }
    #[inline(always)]
    fn sub(&self, a: &Fp2, b: &Fp2) -> Fp2 {
        Fp2 {
            re: self.field.sub(self.e(a.re), self.e(b.re)).raw(),
            im: self.field.sub(self.e(a.im), self.e(b.im)).raw(),
        }
    }
    #[inline(always)]
    fn mul(&self, a: &Fp2, b: &Fp2) -> Fp2 {
        let f = &self.field;
        if a.im == 0 && b.im == 0 {
            return Fp2 {
                re: f.mul(self.e(a.re), self.e(b.re)).raw(),
                im: 0,
            };
        }
        let rr = f.mul(self.e(a.re), self.e(b.re));
        let ii = f.mul(self.e(a.im), self.e(b.im));
        let ri = f.mul(self.e(a.re), self.e(b.im));
        let ir = f.mul(self.e(a.im), self.e(b.re));
        Fp2 {
            re: f.sub(rr, ii).raw(),
            im: f.add(ri, ir).raw(),
        }
    }
    #[inline(always)]
    fn neg(&self, a: &Fp2) -> Fp2 {
        Fp2 {
            re: self.field.neg(self.e(a.re)).raw(),
            im: self.field.neg(self.e(a.im)).raw(),
        }
    }
    fn inv(&self, a: &Fp2) -> Result<Fp2, String> {
        if self.is_zero(a) {
            return Err(format!("division by zero modulo {}", self.p));
        }
        let f = &self.field;
        let norm = f.add(
            f.mul(self.e(a.re), self.e(a.re)),
            f.mul(self.e(a.im), self.e(a.im)),
        );
        let n = f.inv(&norm);
        Ok(Fp2 {
            re: f.mul(self.e(a.re), n).raw(),
            im: f.neg(f.mul(self.e(a.im), n)).raw(),
        })
    }
    #[inline(always)]
    fn is_zero(&self, a: &Fp2) -> bool {
        a.re == 0 && a.im == 0
    }
    fn gauss(&self, re: &Rational, im: &Rational) -> Result<Fp2, String> {
        let part = |q: &Rational| -> Result<u64, String> {
            let d = mod_prime(q.denom(), self.p);
            if d == 0 {
                return Err(format!("denominator of {q} vanishes modulo {}", self.p));
            }
            let n = self.field.to_element(mod_prime(q.numer(), self.p));
            Ok(self.field.div(&n, &self.field.to_element(d)).raw())
        };
        Ok(Fp2 {
            re: part(re)?,
            im: part(im)?,
        })
    }
    fn sqrt_real(&self, a: &Fp2) -> Result<Fp2, String> {
        if a.im != 0 {
            return Err("square root of a non-real element".into());
        }
        if a.re == 0 {
            return Ok(self.zero());
        }
        // p ≡ 3 (mod 4): x^((p+1)/4) is a root of a residue x.
        let euler = self.base_pow(a.re, (self.p - 1) / 2);
        let (base, imaginary) = if euler == self.field.one().raw() {
            (a.re, false)
        } else {
            (self.field.neg(self.e(a.re)).raw(), true)
        };
        let r = self.base_pow(base, (self.p + 1) / 4);
        Ok(if imaginary {
            Fp2 { re: 0, im: r }
        } else {
            Fp2 { re: r, im: 0 }
        })
    }
}

/// Deterministic Miller-Rabin for 64-bit integers.
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n % p == 0 {
            return n == p;
        }
    }
    let (mut d, mut s) = (n - 1, 0);
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    let mulmod = |a: u64, b: u64| ((a as u128 * b as u128) % n as u128) as u64;
    let powmod = |mut a: u64, mut e: u64| {
        let mut r = 1u64;
        while e > 0 {
            if e & 1 == 1 {
                r = mulmod(r, a);
            }
            a = mulmod(a, a);
            e >>= 1;
        }
        r
    };
    'witness: for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = powmod(a, d);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mulmod(x, x);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

/// Primes p ≡ 11 (mod 12) below 2^62, in decreasing order from `start`.
pub fn primes(count: usize, skip: usize) -> Vec<u64> {
    let mut out = Vec::with_capacity(count);
    let mut p = (1u64 << 62) - 1;
    p -= (p + 1) % 12; // p ≡ 11 (mod 12)
    let mut seen = 0;
    while out.len() < count {
        if is_prime(p) {
            if seen >= skip {
                out.push(p);
            }
            seen += 1;
        }
        p -= 12;
    }
    out
}

/// Accumulates residues of one rational number over several primes.
#[derive(Clone, Debug)]
pub struct Crt {
    pub value: Integer,
    pub modulus: Integer,
}

impl Crt {
    pub fn new(residue: u64, p: u64) -> Self {
        Self {
            value: Integer::from(residue),
            modulus: Integer::from(p),
        }
    }

    pub fn push(&mut self, residue: u64, p: u64) {
        // x = a + M ((b - a) M^{-1} mod p)
        let m_mod_p = mod_prime(&self.modulus, p);
        let a_mod_p = mod_prime(&self.value, p);
        let inv = Integer::from(m_mod_p)
            .invert(&Integer::from(p))
            .expect("distinct primes");
        let t = (Integer::from(residue) - a_mod_p) * inv;
        let t = Integer::from(t.rem_euc(&Integer::from(p)));
        self.value += &self.modulus * t;
        self.modulus *= p;
    }

    /// Wang's rational reconstruction with |n|, d below sqrt(M/2).
    pub fn reconstruct(&self) -> Option<Rational> {
        let m = &self.modulus;
        let bound = Integer::from(m / 2u32).sqrt();
        let (mut r0, mut r1) = (m.clone(), Integer::from(self.value.clone().rem_euc(m)));
        let (mut t0, mut t1) = (Integer::new(), Integer::from(1));
        while r1 > bound {
            let (q, r) = r0.clone().div_rem_floor(r1.clone());
            r0 = std::mem::replace(&mut r1, r);
            let t = t0 - &q * &t1;
            t0 = std::mem::replace(&mut t1, t);
        }
        if t1 == 0 || Integer::from(t1.abs_ref()) > bound {
            return None;
        }
        if Integer::from(r1.gcd_ref(&t1)) != 1 {
            return None;
        }
        Some(Rational::from((r1, t1)))
    }
}

/// 320-bit complex numbers. Rationals map exactly up to rounding.
#[derive(Clone, Debug)]
pub struct HighPrecision {
    pub bits: u32,
}

impl Default for HighPrecision {
    fn default() -> Self {
        Self { bits: 320 }
    }
}

impl HighPrecision {
    pub fn complex(&self, re: f64, im: f64) -> Complex {
        Complex::with_val(self.bits, (re, im))
    }
    pub fn to_f64(z: &Complex) -> (f64, f64) {
        (z.real().to_f64(), z.imag().to_f64())
    }
}

impl Ring for HighPrecision {
    type E = Complex;
    fn zero(&self) -> Complex {
        Complex::new(self.bits)
    }
    fn one(&self) -> Complex {
        Complex::with_val(self.bits, 1)
    }
    fn add(&self, a: &Complex, b: &Complex) -> Complex {
        Complex::with_val(self.bits, a + b)
    }
    fn sub(&self, a: &Complex, b: &Complex) -> Complex {
        Complex::with_val(self.bits, a - b)
    }
    fn mul(&self, a: &Complex, b: &Complex) -> Complex {
        Complex::with_val(self.bits, a * b)
    }
    fn neg(&self, a: &Complex) -> Complex {
        Complex::with_val(self.bits, -a)
    }
    fn inv(&self, a: &Complex) -> Result<Complex, String> {
        if a.is_zero() {
            return Err("division by zero".into());
        }
        Ok(Complex::with_val(self.bits, a.recip_ref()))
    }
    fn is_zero(&self, a: &Complex) -> bool {
        a.is_zero()
    }
    fn gauss(&self, re: &Rational, im: &Rational) -> Result<Complex, String> {
        Ok(Complex::with_val(
            self.bits,
            (Float::with_val(self.bits, re), Float::with_val(self.bits, im)),
        ))
    }
    fn sqrt_real(&self, a: &Complex) -> Result<Complex, String> {
        Ok(Complex::with_val(self.bits, a.sqrt_ref()))
    }
}

/// Exact rational from a binary64 value.
pub fn rational_from_f64(x: f64) -> Result<Rational, String> {
    Rational::from_f64(x).ok_or_else(|| format!("non-finite {x}"))
}

/// Parse "n/d" or "n".
pub fn parse_rational(s: &str) -> Result<Rational, String> {
    s.trim()
        .parse::<Rational>()
        .map_err(|e| format!("{s}: {e}"))
}

/// Bits in numerator plus denominator, a size measure for coefficients.
pub fn height_bits(q: &Rational) -> u32 {
    q.numer().significant_bits() + q.denom().significant_bits()
}

pub fn pow_rational(q: &Rational, n: i32) -> Rational {
    Rational::from(q.pow(n))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fp2_is_a_field_with_conjugation_and_square_roots() {
        for p in primes(3, 0) {
            let r = Fp2Ring::new(p).unwrap();
            let i = r.imaginary_unit();
            assert_eq!(r.mul(&i, &i), r.int(-1));
            let three = r.int(3);
            let s3 = r.sqrt_real(&three).unwrap();
            assert_eq!(s3.im, 0, "3 is a residue for p = 11 mod 12");
            assert_eq!(r.mul(&s3, &s3), three);
            let m = r.int(-7);
            let s = r.sqrt_real(&m).unwrap();
            assert_eq!(r.mul(&s, &s), m);
            let z = r
                .gauss(&Rational::from((3, 7)), &Rational::from((-5, 11)))
                .unwrap();
            let zi = r.inv(&z).unwrap();
            assert_eq!(r.mul(&z, &zi), r.one());
        }
    }

    #[test]
    fn crt_reconstructs_signed_rationals() {
        let q = Rational::from((Integer::from(-123456789012345i64), Integer::from(987654321u64)));
        let ps = primes(2, 0);
        let r0 = Fp2Ring::new(ps[0]).unwrap();
        let r1 = Fp2Ring::new(ps[1]).unwrap();
        let a = r0.residues(&r0.rational(&q).unwrap()).0;
        let b = r1.residues(&r1.rational(&q).unwrap()).0;
        let mut c = Crt::new(a, ps[0]);
        c.push(b, ps[1]);
        assert_eq!(c.reconstruct().unwrap(), q);
    }
}
