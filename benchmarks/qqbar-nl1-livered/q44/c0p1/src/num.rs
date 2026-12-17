//! Fixed-precision real and complex helpers on numerica `Float` (MPFR through rug, transitive).
//! Every operation is rounded to nearest at an explicit working precision `p`; transcendental
//! results (which numerica may return at a grown precision) are rounded back to `p`.
use numerica::domains::float::{Float, Real, RoundingDirection};
use numerica::domains::rational::Rational;
pub use numerica::domains::float::{RealLike, SingleFloat};

pub type F = Float;
const N: RoundingDirection = RoundingDirection::Nearest;

#[inline]
pub fn rp(mut x: F, p: u32) -> F {
    if x.prec() != p {
        x.set_prec(p);
    }
    x
}
#[inline]
pub fn fi(p: u32, v: i64) -> F {
    Float::with_val(p, v)
}
#[inline]
pub fn fq(p: u32, q: &Rational) -> F {
    Float::from_rational_round(q, p, N)
}
#[inline]
pub fn add(a: &F, b: &F, p: u32) -> F {
    a.add_round(b, p, N)
}
#[inline]
pub fn sub(a: &F, b: &F, p: u32) -> F {
    a.sub_round(b, p, N)
}
#[inline]
pub fn mul(a: &F, b: &F, p: u32) -> F {
    a.mul_round(b, p, N)
}
#[inline]
pub fn div(a: &F, b: &F, p: u32) -> F {
    a.div_round(b, p, N)
}
#[inline]
pub fn neg(a: &F) -> F {
    -a.clone()
}
#[inline]
pub fn abs(a: &F) -> F {
    if a.is_negative() {
        neg(a)
    } else {
        a.clone()
    }
}
#[inline]
pub fn is_neg(a: &F) -> bool {
    a.is_negative()
}
#[inline]
pub fn ln(a: &F, p: u32) -> F {
    rp(a.log(), p)
}
#[inline]
pub fn exp(a: &F, p: u32) -> F {
    rp(a.exp(), p)
}
#[inline]
pub fn sqrt(a: &F, p: u32) -> F {
    rp(a.sqrt(), p)
}
#[inline]
pub fn pi(p: u32) -> F {
    rp(fi(p, 1).pi(), p)
}
#[inline]
pub fn sinh(a: &F, p: u32) -> F {
    rp(a.sinh(), p)
}
#[inline]
pub fn cosh(a: &F, p: u32) -> F {
    rp(a.cosh(), p)
}
#[inline]
pub fn atan2(y: &F, x: &F, p: u32) -> F {
    rp(y.atan2(x), p)
}
pub fn maxf(a: &F, b: &F) -> F {
    if a > b {
        a.clone()
    } else {
        b.clone()
    }
}
/// 2^k at precision p (k may be negative)
pub fn pow2(k: i64, p: u32) -> F {
    let two = fi(p, 2);
    let mut r = fi(p, 1);
    let mut b = if k >= 0 { two } else { div(&fi(p, 1), &two, p) };
    let mut e = k.unsigned_abs();
    while e > 0 {
        if e & 1 == 1 {
            r = mul(&r, &b, p);
        }
        b = mul(&b, &b, p);
        e >>= 1;
    }
    r
}
/// 10^k at precision p (k may be negative)
pub fn pow10(k: i64, p: u32) -> F {
    let ten = fi(p, 10);
    let mut r = fi(p, 1);
    let mut b = if k >= 0 { ten } else { div(&fi(p, 1), &ten, p) };
    let mut e = k.unsigned_abs();
    while e > 0 {
        if e & 1 == 1 {
            r = mul(&r, &b, p);
        }
        b = mul(&b, &b, p);
        e >>= 1;
    }
    r
}

#[derive(Clone, Debug)]
pub struct Cx {
    pub re: F,
    pub im: F,
}
impl Cx {
    pub fn new(re: F, im: F) -> Cx {
        Cx { re, im }
    }
    pub fn real(re: F, p: u32) -> Cx {
        Cx { re, im: fi(p, 0) }
    }
    pub fn zero(p: u32) -> Cx {
        Cx { re: fi(p, 0), im: fi(p, 0) }
    }
    pub fn add(&self, o: &Cx, p: u32) -> Cx {
        Cx { re: add(&self.re, &o.re, p), im: add(&self.im, &o.im, p) }
    }
    pub fn sub(&self, o: &Cx, p: u32) -> Cx {
        Cx { re: sub(&self.re, &o.re, p), im: sub(&self.im, &o.im, p) }
    }
    pub fn mul(&self, o: &Cx, p: u32) -> Cx {
        Cx {
            re: sub(&mul(&self.re, &o.re, p), &mul(&self.im, &o.im, p), p),
            im: add(&mul(&self.re, &o.im, p), &mul(&self.im, &o.re, p), p),
        }
    }
    pub fn scale(&self, x: &F, p: u32) -> Cx {
        Cx { re: mul(&self.re, x, p), im: mul(&self.im, x, p) }
    }
    pub fn divr(&self, x: &F, p: u32) -> Cx {
        Cx { re: div(&self.re, x, p), im: div(&self.im, x, p) }
    }
    pub fn div(&self, o: &Cx, p: u32) -> Cx {
        // scaled division (Smith) to avoid overflow and keep accuracy
        if abs(&o.re) >= abs(&o.im) {
            let r = div(&o.im, &o.re, p);
            let d = add(&o.re, &mul(&o.im, &r, p), p);
            Cx {
                re: div(&add(&self.re, &mul(&self.im, &r, p), p), &d, p),
                im: div(&sub(&self.im, &mul(&self.re, &r, p), p), &d, p),
            }
        } else {
            let r = div(&o.re, &o.im, p);
            let d = add(&mul(&o.re, &r, p), &o.im, p);
            Cx {
                re: div(&add(&mul(&self.re, &r, p), &self.im, p), &d, p),
                im: div(&sub(&mul(&self.im, &r, p), &self.re, p), &d, p),
            }
        }
    }
    pub fn abs(&self, p: u32) -> F {
        sqrt(&add(&mul(&self.re, &self.re, p), &mul(&self.im, &self.im, p), p), p)
    }
    /// principal logarithm, arg in (-pi, pi]; only used off the real axis (regulator mode)
    pub fn ln_principal(&self, p: u32) -> Cx {
        Cx { re: ln(&self.abs(p), p), im: atan2(&self.im, &self.re, p) }
    }
}

/// log of a real nonzero x with an infinitesimal imaginary part of sign `sigma` (-1: x - i0).
pub fn ln_real_i0(x: &F, sigma: i32, pi_: &F, p: u32) -> Cx {
    let m = ln(&abs(x), p);
    if is_neg(x) {
        Cx { re: m, im: if sigma < 0 { neg(pi_) } else { pi_.clone() } }
    } else {
        Cx { re: m, im: fi(p, 0) }
    }
}

/// g0(w) = log(1+w)/w by its power series, |w| <= 1/4 assumed (about p/2 terms).
pub fn g0_series(w: &Cx, p: u32) -> Cx {
    let tol = pow2(-(p as i64) - 8, p);
    let mut sum = Cx::real(fi(p, 1), p);
    let mut pw = Cx::real(fi(p, 1), p);
    let mw = Cx { re: neg(&w.re), im: neg(&w.im) };
    let mut k: i64 = 1;
    loop {
        pw = pw.mul(&mw, p);
        let term = pw.divr(&fi(p, k + 1), p);
        sum = sum.add(&term, p);
        if term.abs(p) < tol || k > 4 * p as i64 {
            break;
        }
        k += 1;
    }
    sum
}
