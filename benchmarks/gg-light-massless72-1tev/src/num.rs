//! MPFR complex numbers (numerica Float) at a global working precision.
use std::sync::atomic::{AtomicU32, Ordering};
use symbolica::domains::float::{Float, Real, RealLike, SingleFloat};
use symbolica::domains::rational::Rational;

pub static PREC: AtomicU32 = AtomicU32::new(256);
pub fn prec() -> u32 {
    PREC.load(Ordering::Relaxed)
}
pub fn fl(x: f64) -> Float {
    Float::with_val(prec(), x)
}
pub fn fi(x: i64) -> Float {
    Float::with_val(prec(), x)
}
pub fn fq(r: &Rational) -> Float {
    Float::new(prec()).from_rational(r)
}
pub fn fparse(s: &str) -> Float {
    Float::parse(s, Some(prec())).unwrap_or_else(|e| panic!("parse {s}: {e}"))
}
pub fn fzero() -> Float {
    Float::new(prec())
}
pub fn pi() -> Float {
    fzero().pi()
}
pub fn euler() -> Float {
    fzero().euler()
}
pub fn fabs(x: &Float) -> Float {
    x.norm()
}
pub fn fmax(a: Float, b: &Float) -> Float {
    if *b > a { b.clone() } else { a }
}
pub fn e3(x: &Float) -> String {
    format!("{:.3e}", x.to_f64())
}
pub fn sig(x: &Float, d: usize) -> String {
    if x.is_zero() { "0".into() } else { format!("{:.*e}", d - 1, x) }
}

#[derive(Clone, Debug)]
pub struct C {
    pub re: Float,
    pub im: Float,
}
impl C {
    pub fn new(re: Float, im: Float) -> C {
        C { re, im }
    }
    pub fn zero() -> C {
        C::new(fzero(), fzero())
    }
    pub fn real(re: Float) -> C {
        C::new(re, fzero())
    }
    pub fn one() -> C {
        C::real(fi(1))
    }
    pub fn i() -> C {
        C::new(fzero(), fi(1))
    }
    pub fn ri(re: i64, im: i64) -> C {
        C::new(fi(re), fi(im))
    }
    pub fn is_zero(&self) -> bool {
        self.re.is_zero() && self.im.is_zero()
    }
    pub fn conj(&self) -> C {
        C::new(self.re.clone(), -self.im.clone())
    }
    pub fn add(&self, o: &C) -> C {
        C::new(self.re.clone() + &o.re, self.im.clone() + &o.im)
    }
    pub fn sub(&self, o: &C) -> C {
        C::new(self.re.clone() - &o.re, self.im.clone() - &o.im)
    }
    pub fn neg(&self) -> C {
        C::new(-self.re.clone(), -self.im.clone())
    }
    pub fn mul(&self, o: &C) -> C {
        if self.is_zero() || o.is_zero() {
            return C::zero();
        }
        C::new(
            self.re.clone() * &o.re - self.im.clone() * &o.im,
            self.re.clone() * &o.im + self.im.clone() * &o.re,
        )
    }
    pub fn scale(&self, f: &Float) -> C {
        C::new(self.re.clone() * f, self.im.clone() * f)
    }
    pub fn div(&self, o: &C) -> C {
        let d = o.re.clone() * &o.re + o.im.clone() * &o.im;
        let n = self.mul(&o.conj());
        C::new(n.re / &d, n.im / &d)
    }
    pub fn abs(&self) -> Float {
        (self.re.clone() * &self.re + self.im.clone() * &self.im).sqrt()
    }
    pub fn sqrt_real(x: &Float) -> Float {
        x.sqrt()
    }
}
