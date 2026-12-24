//! Laurent constants: Gamma quotients, coupling, on-shell mass and field, light bubble, anomalous dimensions.
use crate::assembly::lau::*;
use crate::assembly::num::*;
pub const REL: i32 = 4; // relative orders kept in Gamma quotients (zeta values through weight 4)
/// exp(gamma*g*e) * prod Gamma(n+c e) / prod Gamma(n+c e); the Euler constant must cancel exactly
pub fn gprod(num: &[(i64, i64)], den: &[(i64, i64)], g: i64) -> Lau {
    let s: i64 = num.iter().map(|x| x.1).sum::<i64>() - den.iter().map(|x| x.1).sum::<i64>();
    assert!(s == g, "Euler constant does not cancel: {s} {g}");
    // ln Gamma(1+x) = -gamma x + sum_k zeta(k) (-x)^k/k
    let mut l = vec![zero(); REL as usize + 1];
    for (set, sg) in [(num, 1i64), (den, -1)] { for &(_, c) in set { for k in 2..=REL as usize {
        l[k] = &l[k] + &(&zeta(k) * &q(sg * (-c).pow(k as u32), k as i64)); } } }
    let mut e = vec![qi(1)]; // exponentiate
    for k in 1..=REL as usize { let mut s = zero(); for j in 1..=k { s = &s + &(&(&l[j] * &qi(j as i64)) * &e[k - j]); } e.push(dy(&(&s / &qi(k as i64)))); }
    let mut r = Lau::known(0, e.into_iter().map(C::r).collect());
    for (set, inv) in [(num, false), (den, true)] { for &(n, c) in set {
        if n >= 1 { for j in 1..n { r = r.mul(&lin(j, c, inv)); } } else { for j in n..=0 { r = r.mul(&lin(j, c, !inv)); } } } }
    r
}
/// (j + c e) or its inverse
pub fn lin(j: i64, c: i64, inv: bool) -> Lau {
    let r = |x: Q| C::r(x);
    if !inv { return Lau::exact(0, vec![r(qi(j)), r(qi(c))]); }
    if j == 0 { assert!(c != 0, "pole of Gamma without regulator"); return Lau::exact(-1, vec![r(q(1, c))]); }
    let mut v = vec![q(1, j)]; for _ in 0..REL + 4 { let t = &(v.last().unwrap() * &q(-c, 1)) / &qi(j); v.push(t); }
    Lau::known(0, v.into_iter().map(r).collect())
}
pub fn poly(c: &[Q]) -> Lau { Lau::exact(0, c.iter().map(|x| C::r(x.clone())).collect()) }
pub fn mono(k: i32, x: Q) -> Lau { Lau::exact(k, vec![C::r(x)]) }
/// on-shell integral with gluon power a = a0 + a1 e and quark power b
pub fn ios(a0: i64, a1: i64, b: i64) -> Lau {
    gprod(&[(a0 + b - 2, a1 + 1), (4 - 2 * a0 - b, -2 - 2 * a1)], &[(b, 0), (4 - a0 - b, -2 - a1)], 1)
}
/// light bubble without (mu^2/(-s))^e, per flavour
pub fn bubble() -> Lau { // -T_F 2(d-2)/(d-1) e^{ge} G(e)G(1-e)^2/G(2-2e)
    gprod(&[(0, 1), (1, -1), (1, -1)], &[(2, -2)], 1).mul(&poly(&[qi(-2), qi(2)])).mul(&lin(3, -2, true))
}
pub fn cf() -> Q { q(4, 3) }
/// (Sigma/m, dSigma/dpslash) for gluon power 1 + a1 e, without coupling factors
pub fn onshell(a1: i64) -> (Lau, Lau) {
    let dm2 = poly(&[qi(2), qi(-2)]); let d = poly(&[qi(4), qi(-2)]);
    let (i1, i0, j1, j0) = (ios(1, a1, 1), ios(0, a1, 1), ios(1, a1, 2), ios(0, a1, 2));
    let im1 = ios(-1, a1, 2); let h = q(1, 2);
    let sig = i1.sc(&qi(2)).sub(&dm2.mul(&i0).sc(&h));
    let ip1 = j1.add(&j0.sub(&i1).sc(&h)); let ip0 = j0.add(&im1.sub(&i0).sc(&h));
    let a = dm2.mul(&i1.add(&i0.sc(&h))).sc(&qi(-1));
    let b = dm2.mul(&ip1.add(&ip0.sub(&i1).sc(&h)).sub(&i0.sc(&h))).sc(&qi(-1)).add(&d.mul(&ip1)).sc(&qi(2));
    (sig.sc(&cf()), a.add(&b).sc(&cf()))
}
/// all scale dependent one-body constants, l = ln(mu^2/m^2)
#[derive(Clone)]
pub struct K { pub a1l: Lau, pub a1g: Lau, pub h: Lau, pub b1: Lau, pub c1: Lau, pub a2l: Lau, pub b2: Lau, pub c2: Lau, pub pi: Lau }
pub fn base() -> &'static (Lau, Lau, Lau, Lau, Lau, Lau) { // h, sigma1, field1, sigma2, field2, bubble at l=0
    static T: std::sync::OnceLock<(Lau, Lau, Lau, Lau, Lau, Lau)> = std::sync::OnceLock::new();
    T.get_or_init(|| { let (s1, f1) = onshell(0); let (s2, f2) = onshell(1); let p = bubble();
        (gprod(&[(0, 1)], &[], 1).sc(&q(2, 3)), s1, f1, s2.mul(&p), f2.mul(&p), p) })
}
pub fn constants(s: &Q, l: &Q) -> K {
    let (h, s1, f1, s2, f2, p) = base(); let e = Lau::exp(&C::r(l.clone()), 6); let e2 = Lau::exp(&C::r(l * &qi(2)), 6);
    let a1l = mono(-1, q(2, 3)); let a1g = mono(-1, qi(-11));
    let c1 = s1.sc(&qi(-1)).mul(&e); let b1 = f1.mul(&e);
    let lam = C::c(l - &ln(s), pi().clone());
    K { pi: p.mul(&Lau::exp(&lam, 6)), h: h.mul(&e),
        a2l: Lau::exact(-2, vec![C::r(q(-44, 3)), C::r(&(&qi(20) + &q(16, 3)) * &q(1, 4))]),
        c2: s2.sc(&qi(-1)).mul(&e2).add(&a1l.mul(&c1)), b2: f2.mul(&e2).add(&a1l.mul(&b1)), a1l, a1g, c1, b1 }
}
/// Gamma_0, Gamma_0', Gamma_1 (n_l), Gamma_1' (n_l) projected on the tree colour structure
#[derive(Clone)]
pub struct Ga { pub g0: C, pub g0p: Q, pub g1: C, pub g1p: Q }
pub struct Kin { pub s: Q, pub y: [Q; 4], pub c34: Q } // y = 2pI.pj for 13,14,23,24 ; m = 1
pub fn gamma_q_nl() -> Q { &q(2, 3) * &(&q(130, 27) + &(&zeta(2) * &qi(4))) } // C_F T_F (130/27 + 2 pi^2/3)
pub fn gammas(k: &Kin, l: &Q) -> Ga {
    let (t12, t13, t14) = (q(1, 6), q(-7, 6), q(-1, 3));
    let mut re = &t12 * &(l - &ln(&k.s)); let mut im = &t12 * pi();
    for (y, t) in k.y.iter().zip([&t13, &t14, &t14, &t13]) { re = &re + &(t * &(&(l / &qi(2)) - &ln(y))); }
    let coth = &k.c34 / &sqrt(&(&(&k.c34 * &k.c34) - &qi(1)));
    re = &re - &(&t12 * &(&acosh(&k.c34) * &coth)); im = &im + &(&t12 * &(pi() * &coth));
    let cusp = C::c(dy(&re), dy(&im));
    let gc1 = q(-40, 9); let col = qi(2) * &q(-4, 3);
    Ga { g0: cusp.sc(&qi(4)).add(&C::r(&(&qi(-6) + &qi(-4)) * &cf())), g0p: &col * &qi(4),
         g1: cusp.sc(&gc1).add(&C::r(&(&gamma_q_nl() * &qi(2)) + &(&q(80, 9) * &q(2, 3)))), g1p: &col * &gc1 }
}
pub fn b0l() -> Q { q(-2, 3) }
/// Z1 and the n_l part of Z2
pub fn zfac(g: &Ga) -> (Lau, Lau) {
    let r = |x: Q| C::r(x);
    let z1 = Lau::exact(-2, vec![r(&g.g0p / &qi(4)), g.g0.sc(&q(1, 2))]);
    let b0 = b0l();
    let z2 = Lau::exact(-3, vec![r(&(&b0 * &g.g0p) * &q(-3, 16)), r(&g.g1p / &qi(16)).sub(&g.g0.sc(&(&b0 / &qi(4)))), g.g1.sc(&q(1, 4))]);
    (z1, z2)
}
