//! Multiprecision scalars (numerica Float), own complex type, truncated Laurent series in eps,
//! zeta values (Borwein eta acceleration) and Gauss-Legendre nodes. No binary64 intermediates
//! (f64 only as Newton starting guess for GL nodes, refined to full precision).
use numerica::domains::float::{Float, Real, RealLike};

pub type F = Float;
pub fn f(p: u32, x: f64) -> F {
    Float::with_val(p, x)
}
pub fn fi(p: u32, x: i64) -> F {
    Float::with_val(p, x as f64)
}
// All arithmetic is explicitly rounded to nearest at the larger input precision.
// (numerica's operator `+`/`-` on Float shrink the precision after cancellation; we do not use them.)
use numerica::domains::float::RoundingDirection;
fn pp(a: &F, b: &F) -> u32 {
    a.prec().max(b.prec())
}
pub fn add(a: &F, b: &F) -> F {
    a.add_round(b, pp(a, b), RoundingDirection::Nearest)
}
pub fn sub(a: &F, b: &F) -> F {
    a.sub_round(b, pp(a, b), RoundingDirection::Nearest)
}
pub fn mul(a: &F, b: &F) -> F {
    a.mul_round(b, pp(a, b), RoundingDirection::Nearest)
}
pub fn div(a: &F, b: &F) -> F {
    a.div_round(b, pp(a, b), RoundingDirection::Nearest)
}
pub fn neg(a: &F) -> F {
    -a.clone()
}

#[derive(Clone, Debug)]
pub struct C {
    pub re: F,
    pub im: F,
}
impl C {
    pub fn new(re: F, im: F) -> C {
        C { re, im }
    }
    pub fn r(re: F) -> C {
        let p = re.prec();
        C { re, im: f(p, 0.0) }
    }
    pub fn zero(p: u32) -> C {
        C { re: f(p, 0.0), im: f(p, 0.0) }
    }
    pub fn add(&self, o: &C) -> C {
        C { re: add(&self.re, &o.re), im: add(&self.im, &o.im) }
    }
    pub fn sub(&self, o: &C) -> C {
        C { re: sub(&self.re, &o.re), im: sub(&self.im, &o.im) }
    }
    pub fn mul(&self, o: &C) -> C {
        C {
            re: sub(&mul(&self.re, &o.re), &mul(&self.im, &o.im)),
            im: add(&mul(&self.re, &o.im), &mul(&self.im, &o.re)),
        }
    }
    pub fn scale(&self, x: &F) -> C {
        C { re: mul(&self.re, x), im: mul(&self.im, x) }
    }
    pub fn inv(&self) -> C {
        let n = add(&mul(&self.re, &self.re), &mul(&self.im, &self.im));
        C { re: div(&self.re, &n), im: neg(&div(&self.im, &n)) }
    }
    pub fn div(&self, o: &C) -> C {
        self.mul(&o.inv())
    }
    pub fn abs(&self) -> F {
        add(&mul(&self.re, &self.re), &mul(&self.im, &self.im)).sqrt()
    }
    /// log on the lower sheet: arg in [-pi, pi); Im z = 0 (either sign of zero) with Re z < 0 maps to -i pi.
    /// returns (log, violated) where violated = Im z > 0 strictly with Re z < 0 (crossing the cut from above)
    pub fn log_lower(&self) -> (C, bool) {
        let p = self.re.prec();
        let m = self.abs().log();
        let mut a = self.im.atan2(&self.re);
        let zero = f(p, 0.0);
        let viol = self.im > zero && self.re < zero;
        if self.re < zero {
            if self.im == zero {
                // on the negative axis, +0 or -0: the -i0 side. (atan2(-0, x<0) is already -pi; subtracting
                // 2 pi from it, as an earlier revision did, gave -3 pi.)
                a = neg(&self.re.pi());
            } else if self.im > zero {
                // above the cut (counted as a violation): continue to the -i0 sheet
                a = sub(&a, &mul(&self.re.pi(), &fi(p, 2)));
            }
        }
        (C { re: m, im: a }, viol)
    }
    pub fn to_f64(&self) -> (f64, f64) {
        (self.re.to_f64(), self.im.to_f64())
    }
}

/// truncated Laurent series sum_{k=LO}^{LO+N-1} c_k eps^k, `hi` = highest order that is complete
pub const LO: i32 = -4;
pub const NS: usize = 11; // orders -4..6
#[derive(Clone, Debug)]
pub struct S {
    pub c: Vec<C>,
    pub hi: i32,
    pub p: u32,
}
impl S {
    pub fn zero(p: u32) -> S {
        S { c: vec![C::zero(p); NS], hi: LO + NS as i32 - 1, p }
    }
    pub fn get(&self, k: i32) -> C {
        self.c[(k - LO) as usize].clone()
    }
    pub fn set(&mut self, k: i32, v: C) {
        self.c[(k - LO) as usize] = v;
    }
    pub fn cst(z: C, p: u32) -> S {
        let mut s = S::zero(p);
        s.set(0, z);
        s
    }
    /// lowest order with a nonzero coefficient (or hi+1)
    pub fn lowest(&self) -> i32 {
        let z = f(self.p, 0.0);
        for k in LO..=self.hi {
            let v = self.get(k);
            if v.re != z || v.im != z {
                return k;
            }
        }
        self.hi + 1
    }
    pub fn add(&self, o: &S) -> S {
        let mut r = S::zero(self.p);
        for i in 0..NS {
            r.c[i] = self.c[i].add(&o.c[i]);
        }
        r.hi = self.hi.min(o.hi);
        r
    }
    pub fn sub(&self, o: &S) -> S {
        let mut r = S::zero(self.p);
        for i in 0..NS {
            r.c[i] = self.c[i].sub(&o.c[i]);
        }
        r.hi = self.hi.min(o.hi);
        r
    }
    pub fn scale(&self, z: &C) -> S {
        let mut r = self.clone();
        for v in r.c.iter_mut() {
            *v = v.mul(z);
        }
        r
    }
    pub fn mul(&self, o: &S) -> S {
        let mut r = S::zero(self.p);
        let (la, lb) = (self.lowest(), o.lowest());
        for i in LO..=self.hi {
            for j in LO..=o.hi {
                let k = i + j;
                if k < LO || k > LO + NS as i32 - 1 {
                    continue;
                }
                let t = self.get(i).mul(&o.get(j));
                let cur = r.get(k);
                r.set(k, cur.add(&t));
            }
        }
        r.hi = (self.hi + lb).min(o.hi + la).min(LO + NS as i32 - 1);
        for k in (r.hi + 1)..=(LO + NS as i32 - 1) {
            r.set(k, C::zero(self.p));
        }
        r
    }
    /// shift by eps^n
    pub fn shift(&self, n: i32) -> S {
        let mut r = S::zero(self.p);
        for k in LO..=self.hi {
            let t = k + n;
            if t >= LO && t <= LO + NS as i32 - 1 {
                r.set(t, self.get(k));
            }
        }
        r.hi = (self.hi + n).min(LO + NS as i32 - 1);
        r
    }
    /// exp of a series with vanishing orders <= 0
    pub fn exp0(&self) -> S {
        let p = self.p;
        let mut term = S::cst(C::r(f(p, 1.0)), p);
        let mut acc = term.clone();
        for n in 1..=(NS as i64) {
            term = term.mul(self).scale(&C::r(div(&f(p, 1.0), &fi(p, n))));
            acc = acc.add(&term);
        }
        acc.hi = self.hi.min(LO + NS as i32 - 1);
        acc
    }
    /// inverse of a series with nonzero order-0 leading term and no negative orders
    pub fn inv0(&self) -> S {
        let p = self.p;
        let a0 = self.get(0);
        let ia0 = a0.inv();
        let mut r = S::zero(p);
        r.set(0, ia0.clone());
        let top = LO + NS as i32 - 1;
        for k in 1..=top {
            let mut acc = C::zero(p);
            for j in 1..=k {
                acc = acc.add(&self.get(j).mul(&r.get(k - j)));
            }
            r.set(k, C::zero(p).sub(&acc.mul(&ia0)));
        }
        r.hi = self.hi;
        r
    }
}
/// series a + b eps (exact)
pub fn lin(p: u32, a: f64, b: f64) -> S {
    let mut s = S::zero(p);
    s.set(0, C::r(f(p, a)));
    s.set(1, C::r(f(p, b)));
    s
}
/// exp(c eps) for complex c
pub fn eexp(c: &C) -> S {
    let p = c.re.prec();
    let mut s = S::zero(p);
    s.set(1, c.clone());
    s.exp0()
}

/// zeta(k) via Borwein's accelerated eta series; extra guard bits
pub fn zeta(k: u32, p: u32) -> F {
    let pp = p + 64;
    let n: i64 = (pp as f64 * 0.394) as i64 + 10; // 5.83^-n < 2^-pp
    // d_k = n sum_{i=0}^{k} (n+i-1)! 4^i / ((n-i)! (2i)!)
    let mut d = Vec::with_capacity(n as usize + 1);
    let mut term = div(&f(pp, 1.0), &fi(pp, n)); // i=0: (n-1)!/n! = 1/n
    let mut acc = term.clone();
    d.push(mul(&fi(pp, n), &acc));
    for i in 1..=n {
        // term_i / term_{i-1} = (n+i-1) * 4 * (n-i+1) / ((2i)(2i-1))
        term = mul(&term, &div(&mul(&fi(pp, (n + i - 1) * 4), &fi(pp, n - i + 1)), &fi(pp, (2 * i) * (2 * i - 1))));
        acc = add(&acc, &term);
        d.push(mul(&fi(pp, n), &acc));
    }
    let dn = d[n as usize].clone();
    let mut s = f(pp, 0.0);
    for kk in 0..n {
        let base = fi(pp, kk + 1);
        let mut pw = f(pp, 1.0);
        for _ in 0..k {
            pw = mul(&pw, &base);
        }
        let t = div(&sub(&d[kk as usize], &dn), &pw);
        if kk % 2 == 0 {
            s = add(&s, &t);
        } else {
            s = sub(&s, &t);
        }
    }
    let eta = neg(&div(&s, &dn));
    // zeta = eta / (1 - 2^{1-k})
    let mut two = f(pp, 1.0);
    for _ in 0..(k - 1) {
        two = mul(&two, &f(pp, 2.0));
    }
    let z = div(&eta, &sub(&f(pp, 1.0), &div(&f(pp, 1.0), &two)));
    let mut z = z;
    z.set_prec(p);
    z
}

/// Gauss-Legendre nodes/weights on [0,1]
pub fn gauss_legendre(n: usize, p: u32) -> Vec<(F, F)> {
    let pp = p + 32;
    let mut out = Vec::with_capacity(n);
    let one = f(pp, 1.0);
    for i in 1..=n {
        let mut x = f(pp, (std::f64::consts::PI * (i as f64 - 0.25) / (n as f64 + 0.5)).cos());
        let mut dp = one.clone();
        for _it in 0..60 {
            let (mut p0, mut p1) = (one.clone(), x.clone());
            for k in 1..n {
                let p2 = div(&sub(&mul(&mul(&fi(pp, 2 * k as i64 + 1), &x), &p1), &mul(&fi(pp, k as i64), &p0)), &fi(pp, k as i64 + 1));
                p0 = p1;
                p1 = p2;
            }
            // P_n = p1, P_{n-1} = p0
            dp = div(&mul(&fi(pp, n as i64), &sub(&mul(&x, &p1), &p0)), &sub(&mul(&x, &x), &one));
            let dx = div(&p1, &dp);
            x = sub(&x, &dx);
            let small = dx.fabs() < div(&one, &f(pp, 2.0).powf(&fi(pp, pp as i64 - 8)));
            if small {
                break;
            }
        }
        let w = div(&f(pp, 2.0), &mul(&sub(&one, &mul(&x, &x)), &mul(&dp, &dp)));
        let t = div(&add(&one, &x), &f(pp, 2.0));
        let w2 = div(&w, &f(pp, 2.0));
        let (mut t, mut w2) = (t, w2);
        t.set_prec(p);
        w2.set_prec(p);
        out.push((t, w2));
    }
    out
}
pub trait FAbs {
    fn fabs(&self) -> F;
}
impl FAbs for F {
    fn fabs(&self) -> F {
        if *self < f(self.prec(), 0.0) { neg(self) } else { self.clone() }
    }
}

#[cfg(test)]
mod branch_tests {
    use super::*;
    const P: u32 = 256;
    fn arg_over_pi(re: F, im: F) -> (f64, bool) {
        let z = C::new(re, im);
        let (l, v) = z.log_lower();
        (div(&l.im, &f(P, 0.0).pi()).to_f64(), v)
    }
    #[test]
    fn log_lower_negative_axis_both_signed_zeros() {
        let pz = f(P, 0.0);
        let nz = neg(&f(P, 0.0));
        assert!(nz.is_sign_negative_like(), "test needs a genuine -0");
        for im in [pz, nz] {
            let (a, v) = arg_over_pi(f(P, -2.0), im);
            assert_eq!(a, -1.0, "Im = +-0, Re < 0 must give -i pi");
            assert!(!v);
        }
    }
    #[test]
    fn log_lower_off_axis_and_positive_axis() {
        // arg/pi differs from -1 by ~1.6e-31 here, below binary64 resolution: test the offset arg/pi + 1 at P bits
        let off = |re: F, im: F| -> (F, bool) {
            let (l, v) = C::new(re, im).log_lower();
            (add(&div(&l.im, &f(P, 0.0).pi()), &f(P, 1.0)), v)
        };
        let (o, v) = off(f(P, -2.0), f(P, -1e-30));
        assert!(o > f(P, 0.0) && o < f(P, 1e-3), "just below the cut: arg slightly above -pi, offset {}", o.to_f64());
        assert!(!v);
        let (o, v) = off(f(P, -2.0), f(P, 1e-30));
        assert!(o < f(P, 0.0) && o > f(P, -1e-3), "above the cut: continued to the -i0 sheet, offset {}", o.to_f64());
        assert!(v, "Im > 0 with Re < 0 is a recorded violation");
        let (a, _) = arg_over_pi(f(P, 2.0), neg(&f(P, 0.0)));
        assert_eq!(a, 0.0);
    }
    trait SignNeg {
        fn is_sign_negative_like(&self) -> bool;
    }
    impl SignNeg for F {
        fn is_sign_negative_like(&self) -> bool {
            // 1/(-0) = -inf
            div(&f(P, 1.0), self).to_f64() == f64::NEG_INFINITY
        }
    }
}
