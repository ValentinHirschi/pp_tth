//! Renormalisation constants as polynomials in N, n_h and n_l.
//!
//! `a = alpha_s/(4 pi)` with n_l flavours and the top decoupled at zero momentum. Two-loop mass,
//! field and decoupling constants: arXiv:2402.03301, App. A.1; closed top in the outer gluons:
//! arXiv:0707.4139, eq. (22); closed top in the outer light quarks: from the massive one-loop
//! bubble in the massless self energy at zero momentum.
use crate::series::Ser;
use oneloop_live::kinematics::Channel;
use oneloop_live::num::{C, Constants, Real, exp_e, gamma_series_with};

pub struct Constants2<T> {
    /// Top mass (and Yukawa coupling), one and two loops.
    pub delta1: Ser<T>, pub delta2: Ser<T>,
    /// Z_ext Z_Q Z_a Z_y at one and two loops.
    pub z1: Ser<T>, pub z2: Ser<T>,
    /// z_a + Z1
    pub loop_factor: Ser<T>,
}
pub fn cf<T: Real>() -> Ser<T> { Ser::real((1, 0, 0), 0, &[T::ratio(1, 2)]).add(&Ser::real((-1, 0, 0), 0, &[T::ratio(-1, 2)])) }
pub fn ca<T: Real>() -> Ser<T> { Ser::real((1, 0, 0), 0, &[T::one()]) }
fn heavy<T: Real>() -> Ser<T> { Ser::real((0, 1, 0), 0, &[T::one()]) }
fn light<T: Real>() -> Ser<T> { Ser::real((0, 0, 1), 0, &[T::one()]) }
fn rational<T: Real>(num: &[i64], den: &[i64], n: usize) -> Vec<T> {
    let mut out: Vec<T> = vec![];
    for k in 0..n { let mut v = T::int(num.get(k).copied().unwrap_or(0)); for j in 1..=k.min(den.len() - 1) { v -= T::int(den[j]) * out[k - j]; } out.push(v / T::int(den[0])); }
    out
}
impl<T: Real> Constants2<T> {
    pub fn new(channel: Channel, l: T, k: &Constants<T>) -> Self {
        let q = T::ratio;
        let (cf, ca, nh, nl) = (cf::<T>(), ca::<T>(), heavy::<T>(), light::<T>());
        let tf = q(1, 2);
        let k0 = (0, 0, 0);
        let g = gamma_series_with::<T>(8, k);
        let e = exp_e(C::real(l), 8);
        let a: Vec<T> = (0..8).map(|n| (0..=n).fold(T::ZERO, |s, j| s + g[j].re * e[n - j].re)).collect();
        let c = |j: usize| if j == 0 { T::int(3) } else { T::int(1 << (j + 1)) };
        let m: Vec<T> = (0..8).map(|n| (0..=n).fold(T::ZERO, |s, j| s + c(j) * a[n - j])).collect();
        let delta1 = Ser::real(k0, -1, &m).mul(&cf).scale(-T::one());
        let zh = Ser::real((0, 1, 0), -1, &a).scale(q(4, 3) * tf);
        let zeta1 = Ser::real((0, 1, 0), 0, &a[1..]).scale(q(4, 3) * tf);
        let z0 = Ser::real(k0, -1, &[q(-11, 3)]).mul(&ca);
        let zl = Ser::real((0, 0, 1), -1, &[q(4, 3) * tf]);
        let s = |v: [T; 3]| Ser::real(k0, -2, &v).scale(T::int(4));
        let (p2, z3) = (k.pi * k.pi, k.zeta3);
        let x = p2 * T::int(2).ln();
        let l2 = l * l;
        let zq_cf = s([q(9, 8), q(51, 16) + q(9, 4) * l, q(433, 32) + q(51, 8) * l + q(9, 4) * l2 - q(49, 16) * p2 + T::int(4) * x - T::int(6) * z3]);
        let zq_ca = s([q(11, 8), q(-127, 48), q(-1705, 96) - q(215, 24) * l - q(11, 8) * l2 + q(5, 4) * p2 - T::int(2) * x + T::int(3) * z3]);
        let zq_nh = s([T::ZERO, q(1, 4) + l, q(947, 72) + q(11, 6) * l + q(3, 2) * l2 - q(5, 4) * p2]);
        let zq_nl = s([q(-1, 2), q(11, 12), q(113, 24) + q(19, 6) * l + q(1, 2) * l2 + q(1, 3) * p2]);
        let zm_cf = s([q(9, 8), q(45, 16) + q(9, 4) * l, q(199, 32) + q(45, 8) * l + q(9, 4) * l2 - q(17, 16) * p2 + T::int(2) * x - T::int(3) * z3]);
        let zm_ca = s([q(11, 8), q(-97, 48), q(-1111, 96) - q(185, 24) * l - q(11, 8) * l2 + q(1, 3) * p2 - x + q(3, 2) * z3]);
        let zm_nh = s([q(-1, 2), q(5, 12), q(143, 24) + q(13, 6) * l + q(1, 2) * l2 - q(2, 3) * p2]);
        let zm_nl = s([q(-1, 2), q(5, 12), q(71, 24) + q(13, 6) * l + q(1, 2) * l2 + q(1, 3) * p2]);
        let zeta_cf = Ser::real(k0, 0, &[T::int(4) * (q(15, 4) + l)]);
        let zeta_ca = Ser::real(k0, 0, &[T::int(4) * (q(-8, 9) + q(5, 3) * l)]);
        let (cff, cfa) = (cf.mul(&cf), cf.mul(&ca));
        let (fh, fl) = (cf.mul(&nh).scale(tf), cf.mul(&nl).scale(tf));
        let shift = zeta1.mul(&delta1);
        let zq2 = zq_cf.mul(&cff).add(&zq_ca.mul(&cfa)).add(&zq_nh.mul(&fh)).add(&zq_nl.mul(&fl)).add(&shift);
        let delta2 = zm_cf.mul(&cff).add(&zm_ca.mul(&cfa)).add(&zm_nh.mul(&fh)).add(&zm_nl.mul(&fl)).add(&shift);
        // Coupling. Only one closed loop can carry beta1.
        let b1 = ca.mul(&ca).scale(q(34, 3));
        let b1f = ca.scale(q(20, 3)).add(&cf.scale(T::int(4))).scale(-tf);
        let pole = |x: &Ser<T>| x.shift(-1).scale(q(-1, 2));
        let z0l = z0.add(&zl);
        let za2 = z0l.mul(&z0l).add(&pole(&b1)).add(&pole(&b1f.mul(&nl))).add(&z0l.mul(&zh).scale(T::int(2))).add(&pole(&b1f.mul(&nh))).add(&zeta_cf.mul(&fh)).add(&zeta_ca.mul(&ca).mul(&nh).scale(tf)).add(&zh.mul(&zh));
        // The two outer light partons, sqrt(Z) for each: one loop and two loops.
        let a2 = { let s = Ser::real(k0, 0, &a); s.mul(&s) };
        let (ext1, residue) = if channel == Channel::Gg {
            let rf = Ser::real((0, 1, 0), -1, &rational::<T>(&[-1, -7, 0, 4], &[2, -1, -8, 4], 6));
            let ra = Ser::real((0, 1, 0), -2, &rational::<T>(&[-3, -11, 1, 15, 0, -4], &[12, 14, -26, -8, 8], 7));
            (zh.scale(-T::one()), a2.mul(&rf.mul(&cf).add(&ra.mul(&ca))).scale(T::int(4) * tf).sub(&z0l.mul(&zh)))
        } else {
            let r = Ser::real((0, 1, 0), -1, &rational::<T>(&[3, 4, -1, -2], &[6, 13, -6, -17, 0, 4], 6));
            (Ser::zero(), a2.mul(&r).mul(&cf))
        };
        let za1 = z0l.add(&zh);
        let one = [&ext1, &delta1, &za1, &delta1];
        let z1 = one.iter().fold(Ser::zero(), |s, x| s.add(x));
        let mut z2 = residue.add(&zq2).add(&za2).add(&delta2);
        for i in 0..4 { for j in i + 1..4 { z2 = z2.add(&one[i].mul(one[j])); } }
        let loop_factor = z1.add(&za1);
        Constants2 { delta1, delta2, z1, z2, loop_factor }
    }
}
