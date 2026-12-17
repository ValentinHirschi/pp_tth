//! Independent analytic route through eps^+2: exact Gauss hypergeometric representations of the
//! same Feynman-parameter integral, summed as convergent power series with epsilon-series
//! coefficients, plus the exact Gamma-function forms of the tadpole and massless bubble.
//!
//!   bubble(0,mt), F = (1-x)(1-qx):  J = 2F1(eps,1;2-eps;q)/(1-eps)
//!     direct   |q|<1      : sum_n (eps)_n/(2-eps)_n q^n / (1-eps)
//!     Pfaff    q<1/2      : sum_n (2-2eps)_n/(2-eps)_n w^n / ((1-q)(1-eps)),  w = q/(q-1)
//!     inverse  |q|>1      : G1(eps) (-q-i0)^(-eps) (1-1/q)^(1-2eps) + sum_n (eps)_n/(2-eps)_n q^(-n) / (q(1-eps)),
//!                           G1 = Gamma(1-eps)^2 / ((1-2eps) Gamma(1-2eps))
//!     threshold 0<q<2     : [1 + y/2 sum_m (1+eps)_m/(1+2eps)_m y^m - R(eps) (y-i0)^(1-2eps) q^(eps-1) / 2] / (1-2eps),
//!                           y = 1-q, R = Gamma(1-eps) Gamma(1+2eps) / Gamma(1+eps)   (z -> 1-z, regular in eps)
//!   bubble(mt,mt), F = 1 - q x(1-x), z = q/4:  J = 2F1(eps,1;3/2;z)
//!     direct   |z|<1      : sum_n (eps)_n/(3/2)_n z^n
//!     Pfaff    z<1/2      : sum_n (3/2-eps)_n/(3/2)_n w^n / (1-z),  w = z/(z-1)
//!     inverse  |z|>1      : G2(eps) (-z-i0)^(-eps) (1-1/z)^(1/2-eps) + sum_n (1/2)_n/(2-eps)_n z^(-n) / (2z(1-eps)),
//!                           G2 = Gamma(3/2) Gamma(1-eps) / Gamma(3/2-eps)
//!     threshold 0<z<2     : sum_n (eps)_n/(1/2+eps)_n y^n / (1-2eps) + A2(eps) (y-i0)^(1/2-eps) z^(-1/2),  y = 1-z,
//!                           A2 = -pi eps [Gamma(1/2+eps)/Gamma(1/2)] / ((1-2eps) Gamma(1+eps))   (z -> 1-z)
//! The series with the smallest convergence ratio is used; ratios above MAX_RATIO are refused
//! (route unavailable, reported) rather than summed slowly.
use crate::keys::Kind;
use crate::mp::*;
use numerica::domains::float::{FloatLike, Real};
use numerica::domains::rational::Rational;

pub const MAX_RATIO: f64 = 0.9;

pub struct HyperResult {
    pub cell: Vec<C>,
    /// truncation bound of the summed series (absolute, on J)
    pub tail: F,
    pub method: &'static str,
    pub ratio: f64,
    pub terms: usize,
}

/// sum_n prod_{m<n} (a + m)/(c + m) * r, with a = a0 + a1 eps, c = c0 + c1 eps.
fn pochhammer_sum(a0: &F, a1: &F, c0: &F, c1: &F, r: &F, prec: u32) -> (Ser, F, usize) {
    let mut term = Ser::one(prec);
    let mut sum = Ser::one(prec);
    let tiny = pow2m(prec + 8, prec);
    let ar = abs(r);
    let mut small = 0;
    let mut n: i64 = 0;
    loop {
        let nn = fi(n, prec);
        term = term
            .mul(&Ser::lin(a0.clone() + &nn, a1.clone()))
            .mul(&Ser::lin_inv(&(c0.clone() + &nn), c1))
            .scale(r);
        sum = sum.add(&term);
        n += 1;
        let tm = term.mag();
        if tm <= tiny.clone() * &maxf(fi(1, prec), sum.mag()) {
            small += 1;
        } else {
            small = 0;
        }
        if (small >= 3 && n > 8) || n > 200_000 {
            // geometric tail bound with the asymptotic ratio inflated by (1 + 4/n)
            let rho = ar.clone() * &(fi(1, prec) + &fq(4, n, prec));
            let one = fi(1, prec);
            let tail = if rho < one { tm * &rho / &(one - &rho) * &fi(4, prec) } else { fi(1, prec) };
            return (sum, tail, n as usize);
        }
    }
}

pub fn mixed(q: &Rational, c: &Consts) -> Option<HyperResult> {
    let p = c.prec;
    let one = fi(1, p);
    let zero = fi(0, p);
    if q.is_zero() {
        let j = Ser::lin_inv(&one, &fi(-1, p));
        return Some(HyperResult { cell: c.cell_from_j(&j), tail: zero, method: "closed q=0", ratio: 0.0, terms: 0 });
    }
    let qf = fr(q, p);
    let qa = q.to_f64().abs();
    let w_ratio = (q.to_f64() / (q.to_f64() - 1.0)).abs();
    let pf_ok = q < &Rational::new(1, 2);
    let mut cands: Vec<(f64, u8)> = vec![];
    if qa < 1.0 {
        cands.push((qa, 0));
    }
    if pf_ok {
        cands.push((w_ratio, 1));
    }
    if qa > 1.0 {
        cands.push((1.0 / qa, 2));
    }
    let y_ratio = (1.0 - q.to_f64()).abs();
    if q > &Rational::new(0, 1) && q < &Rational::new(2, 1) {
        cands.push((y_ratio, 3));
    }
    cands.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    let (ratio, m) = *cands.first()?;
    if ratio > MAX_RATIO {
        return None;
    }
    let inv1m = Ser::lin_inv(&one, &fi(-1, p)); // 1/(1-eps)
    let (j, tail, terms, method) = match m {
        0 => {
            let (s, t, n) = pochhammer_sum(&zero, &one, &fi(2, p), &fi(-1, p), &qf, p);
            (s.mul(&inv1m), t * &fi(2, p), n, "2F1 direct series in q")
        }
        1 => {
            let w = qf.clone() / &(qf.clone() - &one);
            let (s, t, n) = pochhammer_sum(&fi(2, p), &fi(-2, p), &fi(2, p), &fi(-1, p), &w, p);
            let pre = (one.clone() - &qf).inv();
            (s.mul(&inv1m).scale(&pre), t * &fi(2, p) * &abs(&pre), n, "2F1 Pfaff series in q/(q-1)")
        }
        3 => {
            let y = one.clone() - &qf;
            let inv12 = Ser::lin_inv(&one, &fi(-2, p));
            let (sm, t, n) = pochhammer_sum(&one, &one, &one, &fi(2, p), &y, p);
            let first = Ser::one(p).add(&sm.scale(&(y.clone() / &fi(2, p))));
            let mut b = Ser::zero(p);
            if !y.is_fully_zero() {
                // R = exp(lnG(1-eps) + lnG(1+2eps) - lnG(1+eps))
                let r = c.lgamma_one_minus(1).add(&c.lgamma_one_minus(-2)).sub(&c.lgamma_one_minus(-1)).exp0();
                // (y - i0)^(1-2eps) = y exp(-2 eps log(y - i0)); q^(eps-1) = exp(eps log q) / q
                let ly = C::new(abs(&y).log(), if y < zero { -one.pi() } else { zero.clone() });
                let mut e1 = Ser::zero(p);
                e1.0[1] = ly.scale(&fi(-2, p));
                let mut e2 = Ser::zero(p);
                e2.0[1] = C::real(qf.log());
                b = r.mul(&e1.exp0()).mul(&e2.exp0()).scale(&(y.clone() / &qf / &fi(2, p)));
            }
            (first.sub(&b).mul(&inv12), t * &abs(&y) * &fi(2, p), n, "2F1 threshold continuation (z -> 1-z)")
        }
        _ => {
            let iq = qf.inv();
            let (s, t, n) = pochhammer_sum(&zero, &one, &fi(2, p), &fi(-1, p), &iq, p);
            let t2 = s.mul(&inv1m).scale(&iq);
            // G1(eps) = exp(2 lnG(1-eps) - lnG(1-2eps)) / (1-2eps)
            let lg = c.lgamma_one_minus(1).scale(&fi(2, p)).sub(&c.lgamma_one_minus(2));
            let g1 = lg.exp0().mul(&Ser::lin_inv(&one, &fi(-2, p)));
            // (-q - i0)^(-eps): log(-q-i0) = log|q| - i pi [q > 0]
            let lq = C::new(abs(&qf).log(), if qf > zero { -one.pi() } else { zero.clone() });
            let mut e1 = Ser::zero(p);
            e1.0[1] = lq.scale(&fi(-1, p));
            // (1-1/q)^(1-2eps) = (1-1/q) exp(-2 eps log(1-1/q)), 1-1/q > 0 for |q| > 1
            let b = one.clone() - &iq;
            let mut e2 = Ser::zero(p);
            e2.0[1] = C::real(-(fi(2, p) * &b.log()));
            let t1 = g1.mul(&e1.exp0()).mul(&e2.exp0()).scale(&b);
            (t1.add(&t2), t * &fi(2, p) * &abs(&iq), n, "2F1 inverse-argument continuation (q -> 1/q)")
        }
    };
    Some(HyperResult { cell: c.cell_from_j(&j), tail, method, ratio, terms })
}

pub fn equal(q: &Rational, c: &Consts) -> Option<HyperResult> {
    let p = c.prec;
    let one = fi(1, p);
    let zero = fi(0, p);
    if q.is_zero() {
        return Some(HyperResult { cell: c.cell_from_j(&Ser::one(p)), tail: zero, method: "closed q=0", ratio: 0.0, terms: 0 });
    }
    let zr = q / &Rational::new(4, 1);
    let zf = fr(&zr, p);
    let za = zr.to_f64().abs();
    let w_ratio = (zr.to_f64() / (zr.to_f64() - 1.0)).abs();
    let mut cands: Vec<(f64, u8)> = vec![];
    if za < 1.0 {
        cands.push((za, 0));
    }
    if zr < Rational::new(1, 2) {
        cands.push((w_ratio, 1));
    }
    if za > 1.0 {
        cands.push((1.0 / za, 2));
    }
    if zr > Rational::new(0, 1) && zr < Rational::new(2, 1) {
        cands.push(((1.0 - zr.to_f64()).abs(), 3));
    }
    cands.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    let (ratio, m) = *cands.first()?;
    if ratio > MAX_RATIO {
        return None;
    }
    let three_halves = fq(3, 2, p);
    let (j, tail, terms, method) = match m {
        0 => {
            let (s, t, n) = pochhammer_sum(&zero, &one, &three_halves, &zero, &zf, p);
            (s, t, n, "2F1 direct series in q/4")
        }
        1 => {
            let w = zf.clone() / &(zf.clone() - &one);
            let (s, t, n) = pochhammer_sum(&three_halves, &fi(-1, p), &three_halves, &zero, &w, p);
            let pre = (one.clone() - &zf).inv();
            (s.scale(&pre), t * &abs(&pre), n, "2F1 Pfaff series in z/(z-1), z=q/4")
        }
        3 => {
            let y = one.clone() - &zf;
            let inv12 = Ser::lin_inv(&one, &fi(-2, p));
            let (s1, t, n) = pochhammer_sum(&zero, &one, &fq(1, 2, p), &one, &y, p);
            let mut j = s1.mul(&inv12);
            if !y.is_fully_zero() {
                // A2 = -pi eps exp(lnG(1/2+eps) - lnG(1/2) - lnG(1+eps)) / (1-2eps)
                let g = c.lgamma_half_plus().sub(&c.lgamma_one_minus(-1)).exp0();
                let mut eps = Ser::zero(p);
                eps.0[1] = C::real(-one.pi());
                let a2 = eps.mul(&g).mul(&inv12);
                // (y - i0)^(1/2-eps) = s0 exp(-eps log(y - i0)), s0 = sqrt(y) or -i sqrt(|y|)
                let ay = abs(&y);
                let s0 = if y < zero { C::new(zero.clone(), -ay.sqrt()) } else { C::real(ay.sqrt()) };
                let ly = C::new(ay.log(), if y < zero { -one.pi() } else { zero.clone() });
                let mut e1 = Ser::zero(p);
                e1.0[1] = ly.scale(&fi(-1, p));
                let b = a2.mul(&e1.exp0()).scale_c(&s0).scale(&zf.sqrt().inv());
                j = j.add(&b);
            }
            (j, t * &fi(2, p), n, "2F1 threshold continuation (z -> 1-z), z=q/4")
        }
        _ => {
            let iz = zf.inv();
            let (s, t, n) = pochhammer_sum(&fq(1, 2, p), &zero, &fi(2, p), &fi(-1, p), &iz, p);
            let pre2 = (fi(2, p) * &zf).inv();
            let t2 = s.mul(&Ser::lin_inv(&one, &fi(-1, p))).scale(&pre2);
            // G2 = Gamma(3/2) Gamma(1-eps) / Gamma(3/2-eps)
            let lg = c.lgamma_one_minus(1).sub(&c.lgamma_three_halves_minus());
            let g2 = lg.exp0();
            let lz = C::new(abs(&zf).log(), if zf > zero { -one.pi() } else { zero.clone() });
            let mut e1 = Ser::zero(p);
            e1.0[1] = lz.scale(&fi(-1, p));
            let b = one.clone() - &iz;
            let mut e2 = Ser::zero(p);
            e2.0[1] = C::real(-b.log());
            let t1 = g2.mul(&e1.exp0()).mul(&e2.exp0()).scale(&b.sqrt());
            (t1.add(&t2), t * &fi(2, p) * &abs(&pre2), n, "2F1 inverse-argument continuation (z -> 1/z)")
        }
    };
    Some(HyperResult { cell: c.cell_from_j(&j), tail, method, ratio, terms })
}

/// Massless bubble, exact: Gamma(1+eps) Gamma(1-eps)^2 / (Gamma(1-2eps) (1-2eps) eps) (-q-i0)^(-eps).
pub fn massless(q: &Rational, c: &Consts) -> Vec<C> {
    let p = c.prec;
    let one = fi(1, p);
    let zero = fi(0, p);
    if q.is_zero() {
        return vec![C::zero(p); NS];
    }
    let qf = fr(q, p);
    let lq = C::new(abs(&qf).log(), if qf > zero { -one.pi() } else { zero.clone() });
    // eps * cell = exp( lnG(1+eps) + 2 lnG(1-eps) - lnG(1-2eps) - log(1-2eps) - eps log(-q-i0) )
    let mut l = Ser::zero(p);
    l.0[1] = C::real(-c.euler.clone());
    l.0[2] = C::real(c.zeta2.clone() / &fi(2, p));
    l.0[3] = C::real(-(c.zeta3.clone() / &fi(3, p)));
    let l = l.add(&c.lgamma_one_minus(1).scale(&fi(2, p))).sub(&c.lgamma_one_minus(2));
    // -log(1-2eps) = sum 2^k eps^k / k
    let mut lm = Ser::zero(p);
    for k in 1..NS {
        lm.0[k] = C::real(fq(1i64 << k, k as i64, p));
    }
    let mut e = Ser::zero(p);
    e.0[1] = lq.scale(&fi(-1, p));
    l.add(&lm).add(&e).exp0().0
}

/// Tadpole, exact: Gamma(1+eps) / (eps (1-eps)); coefficient of eps^(n-1) is sum_{k<=n} Gamma1_k.
pub fn tadpole(c: &Consts) -> Vec<C> {
    let p = c.prec;
    let mut acc = fi(0, p);
    (0..NS)
        .map(|n| {
            acc = acc.clone() + &c.gamma1[n];
            C::real(acc.clone())
        })
        .collect()
}

/// Ordinary closed forms at eps^-1 and eps^0 (textbook B0 in this raw normalisation) and the exact
/// imaginary part of eps^0, pi * |{x: F(x) < 0}|. Returns [order -1, order 0] and Im measure.
pub fn ordinary(kind: Kind, q: &Rational, c: &Consts) -> (Vec<C>, F) {
    let p = c.prec;
    let one = fi(1, p);
    let zero = fi(0, p);
    let two = fi(2, p);
    let pi = one.pi();
    let g = c.euler.clone();
    let qf = fr(q, p);
    match kind {
        Kind::Tadpole => (vec![C::real(one.clone()), C::real(one - &g)], zero),
        Kind::Massless => {
            if q.is_zero() {
                return (vec![C::zero(p), C::zero(p)], zero);
            }
            let pos = qf > zero;
            let re = two - &g - &abs(&qf).log();
            (vec![C::real(one.clone()), C::new(re, if pos { pi.clone() } else { zero.clone() })], if pos { one } else { zero })
        }
        Kind::Mixed => {
            // -gamma + 2 + (1-q)/q log(1-q-i0)
            if q.is_zero() {
                return (vec![C::real(one.clone()), C::real(one - &g)], zero);
            }
            let omq = one.clone() - &qf;
            if omq.is_fully_zero() {
                return (vec![C::real(one.clone()), C::real(two - &g)], zero);
            }
            let f = omq.clone() / &qf;
            let above = omq < zero;
            let l = C::new(abs(&omq).log(), if above { -pi.clone() } else { zero.clone() });
            let v = l.scale(&f);
            let meas = if above { one.clone() - &qf.inv() } else { zero.clone() };
            (vec![C::real(one.clone()), C::new(two - &g + &v.re, v.im)], meas)
        }
        Kind::Equal => {
            if q.is_zero() {
                return (vec![C::real(one.clone()), C::real(-g)], zero);
            }
            let four = fi(4, p);
            if qf < zero {
                let b = (one.clone() - &(four / &qf)).sqrt();
                let v = b.clone() * &((b.clone() + &one) / &(b - &one)).log();
                (vec![C::real(one.clone()), C::real(two - &g - &v)], zero)
            } else if qf < four {
                let r = (four / &qf - &one).sqrt();
                let v = fi(2, p) * &r * &r.inv().atan2(&one);
                (vec![C::real(one.clone()), C::real(two - &g - &v)], zero)
            } else if qf == four {
                (vec![C::real(one.clone()), C::real(two - &g)], zero)
            } else {
                let b = (one.clone() - &(four / &qf)).sqrt();
                let v = b.clone() * &((one.clone() + &b) / &(one.clone() - &b)).log();
                (vec![C::real(one.clone()), C::new(two - &g - &v, pi * &b)], b)
            }
        }
    }
}
