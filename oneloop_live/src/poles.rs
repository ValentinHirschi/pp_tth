//! Infrared poles of the renormalised two-loop amplitude in any number type, from the tree and the one-loop hard amplitude.
//!
//! M = Z H with minimal Z, a = alpha_s^(5)(mu)/(4 pi), decoupled top quark (Becher and Neubert, arXiv:0904.1021; Ferroglia et al.,
//! arXiv:0907.4791; the gluon matrices of Chen et al., arXiv:2202.02913). At order a^2:
//!   e^-4  G0'^2/32 B                      e^-3  G0'/8 (G0 - 3 b0/2) B
//!   e^-2  (G0^2/8 - b0 G0/4 + G1'/16) B + G0'/4 H1[0]
//!   e^-1  G1/4 B + G0/2 H1[0] + G0'/4 H1[1]
//!
//! The anomalous dimensions exist in two forms with different colour matrices, logarithms and polylogarithms: the mixing matrices in the
//! basis singlet, antisymmetric and symmetric octet; and a sum over T_i.T_j and i f^abc T_1^a T_3^b T_4^c in the ordered basis.
use crate::amplitude::{dipoles, Colours, Fault, Scale};
use crate::kinematics::{mdot, Channel, Event};
use crate::num::{cut, exp_e, Constants, Real, C};
use crate::scalars::{Cut, Path};

pub type Vector<T> = Colours<C<T>>;

fn map2<T: Real>(a: &Vector<T>, b: &Vector<T>, f: impl Fn(C<T>, C<T>) -> C<T>) -> Vector<T> { std::array::from_fn(|k| f(a[k], b[k])) }
pub fn add<T: Real>(a: &Vector<T>, b: &Vector<T>) -> Vector<T> { map2(a, b, |x, y| x + y) }
pub fn sub<T: Real>(a: &Vector<T>, b: &Vector<T>) -> Vector<T> { map2(a, b, |x, y| x - y) }
pub fn times<T: Real>(a: &Vector<T>, f: T) -> Vector<T> { a.map(|x| x.scale(f)) }
fn cut_c<T: Real>(x: C<T>) -> C<T> { C::new(cut(x.re), cut(x.im)) }

fn small<T: Real>() -> f64 { 0.5f64.powi(T::BITS as i32 + 8) }
/// e^x - 1 without loss for small x.
fn expm1<T: Real>(x: T) -> T {
    if x.to_f64().abs() > 0.7 { return x.exp() - T::one(); }
    let (mut s, mut t, mut n) = (T::ZERO, T::one(), 1);
    loop { t = t * x / T::int(n); s += t; n += 1; if t.to_f64().abs() <= small::<T>() * s.to_f64().abs() { return s; } }
}
/// ln((1+z)/(1-z)) for 0 < z < 1, without loss for small z.
fn log_ratio<T: Real>(z: T) -> T {
    if z.to_f64() > 0.3 { return ((T::one() + z) / (T::one() - z)).ln(); }
    let (q, mut p, mut s, mut n) = (z * z, z, T::ZERO, 1);
    loop { let t = p / T::int(n); s += t; p *= q; n += 2; if t.to_f64() <= small::<T>() * s.to_f64() { return s.mul_pow2(1); } }
}
/// Sums of y^k/k^2 and y^k/k^3 for |y| < 1.
fn power_sums<T: Real>(y: T) -> [T; 2] {
    let (mut p, mut s, mut k) = (T::one(), [T::ZERO; 2], 1i64);
    loop {
        p *= y;
        let a = p / T::int(k * k);
        s[0] += a;
        s[1] += a / T::int(k);
        k += 1;
        if p.to_f64().abs() <= small::<T>() * s[0].to_f64().abs() { return s; }
    }
}
/// Li2 and Li3 of exp(-u), u > 0. First way: for u < 3 the expansion in u, whose coefficients are zeta values of even numbers, made
/// from pi^2/6 by a recursion with positive terms; otherwise the power series.
fn polylogs<T: Real>(u: T, k: &Constants<T>) -> [T; 2] {
    if u.to_f64() >= 3.0 { return power_sums((-u).exp()); }
    let z2 = k.pi * k.pi / T::int(6);
    let l = u.ln();
    let (mut a, mut b) = (z2 - u * (T::one() - l) - (u * u).mul_pow2(-2), k.zeta3 - u * z2 + (u * u).half() * (T::ratio(3, 2) - l) + u * u * u / T::int(12));
    let q = { let v = u / k.pi.mul_pow2(1); v * v };
    let (mut p, mut zeta) = (T::one(), vec![z2]);
    for m in 1i64.. {
        // (m + 1/2) zeta(2m) = sum over 0 < j < m of zeta(2j) zeta(2m - 2j)
        if m > 1 { let s = (1..m as usize).fold(T::ZERO, |s, j| s + zeta[j - 1] * zeta[m as usize - j - 1]); zeta.push(s * T::ratio(2, 2 * m + 1)); }
        p = -(p * q);
        let t = p * zeta[m as usize - 1] / T::int(m * (2 * m + 1)) * u;
        a -= t;
        b += t * u / T::int(2 * m + 2);
        if t.to_f64().abs() <= small::<T>() * u.to_f64() { break; }
    }
    [a, b]
}
/// Second way: for u >= 1/2 from the arguments x^2 and -x, otherwise from 1 - x and 1 - 1/x.
fn polylogs_second<T: Real>(u: T, k: &Constants<T>) -> [T; 2] {
    if u.to_f64() >= 0.5 {
        let x = (-u).exp();
        let (p, m) = (power_sums(x * x), power_sums(-x));
        return [p[0].half() - m[0], p[1].mul_pow2(-2) - m[1]];
    }
    let z2 = k.pi * k.pi / T::int(6);
    let q = -expm1(-u);
    let (l, s, r) = (q.ln(), power_sums(q), power_sums(-expm1(u)));
    [z2 + u * l - s[0], k.zeta3 - u * u * u / T::int(6) - z2 * u - (u * u).half() * l - s[1] - r[1]]
}

/// At b = eta - i pi: b coth b, the part of the two-loop cusp function beside it, divided by 8 C_A, and the function g of the three-parton term.
#[derive(Clone, Copy, Debug)]
pub struct Functions<T> { pub b_coth: C<T>, pub f: C<T>, pub g: C<T> }
pub fn functions<T: Real>(eta: T, k: &Constants<T>, second: bool) -> Functions<T> {
    let u = eta.mul_pow2(1);
    let q = -expm1(-u);
    // coth(eta) - 1
    let t = (-u).exp().mul_pow2(1) / q;
    let l = q.ln();
    let z2 = C::real(k.pi * k.pi / T::int(6));
    let [li2, li3] = if second { polylogs_second(u, k) } else { polylogs(u, k) }.map(C::real);
    let b = C::new(eta, -k.pi);
    let b1 = b + C::one();
    let b2 = b * b;
    let b3 = (b2 * b).scale(T::ratio(1, 3));
    let bl = b.scale(l.mul_pow2(1));
    let f1 = b * li2 + li3 - C::real(k.zeta3) + b * z2 + b3;
    let f2 = li2 - bl - b1 * z2 - b2 - b3;
    let f = b1 * li2 + li3 - bl + (f1.scale(T::int(2)) + f2).scale(t) + f1.scale(t * t);
    let g0 = bl - li2;
    Functions { b_coth: b.scale(t + T::one()), f, g: g0 + (b2 + g0 + z2).scale(t) }
}

/// Coefficients of the anomalous dimensions for n_l light flavours; `rest1`: beams and tops. For q qbar the part of the beams of order
/// n_l^0 is missing: only the coefficient of n_l is used there.
struct Numbers<T> { b0: T, cusp1: T, rest0: T, rest1: [T; 2] }
fn numbers<T: Real>(ch: Channel, nl: i64, k: &Constants<T>) -> Numbers<T> {
    let q = T::ratio;
    let p2 = k.pi * k.pi;
    let n = T::int(nl);
    let b0 = T::int(11) - n * q(2, 3);
    let top = q(-392, 9) + p2 * q(8, 3) - k.zeta3 * T::int(16) + n * q(80, 27);
    let (beam0, beam1) = match ch {
        Channel::Gg => (-b0, q(-692, 3) + p2 * q(11, 2) + k.zeta3 * T::int(18) + n * (q(128, 9) - p2 / T::int(3) + q(8, 3))),
        Channel::Qqbar => (T::int(-4), n * (q(260, 81) + p2 * q(4, 9))),
    };
    Numbers { b0, cusp1: q(268, 3) - p2 * T::int(4) - n * q(40, 9), rest0: (beam0 - q(8, 3)).mul_pow2(1), rest1: [beam1.mul_pow2(1), top.mul_pow2(1)] }
}
fn casimir<T: Real>(ch: Channel) -> T { if ch == Channel::Gg { T::int(3) } else { T::ratio(4, 3) } }

/// T_i.T_j for 12, 13, 14, 23, 24, 34 on (T^a T^b, T^b T^a, 1), times 12: [pair][row][column].
const PAIRS: [[[i64; 3]; 3]; 6] = [
    [[-18, 0, 0], [0, -18, 0], [-3, -3, -36]],
    [[-18, 0, -12], [0, 0, 12], [0, 3, 0]],
    [[0, 0, 12], [0, -18, -12], [3, 0, 0]],
    [[0, 0, 12], [0, -18, -12], [3, 0, 0]],
    [[-18, 0, -12], [0, 0, 12], [0, 3, 0]],
    [[2, 0, 0], [0, 2, 0], [-3, -3, -16]],
];
/// The same for q qbar on its octet and singlet structure, times 18.
const PAIRS_Q: [[[i64; 3]; 3]; 6] = {
    let (s, d, c) = ([[3, 0, 0], [0, -24, 0], [0, 0, 0]], [[-21, -18, 0], [-4, 0, 0], [0, 0, 0]], [[-6, 18, 0], [4, 0, 0], [0, 0, 0]]);
    [s, d, c, c, d, s]
};
/// i f^abc T_1^a T_3^b T_4^c on the ordered basis, times 8: [row][column]. The test `colour_matrices` makes it from the generators.
const TRIPLE: [[i64; 3]; 3] = [[-2, -2, -12], [2, 2, 12], [3, -3, 0]];

/// T_i.T_j on a tree, pairs in the order 12, 13, 14, 23, 24, 34.
pub fn charges<T: Real>(ch: Channel, pair: usize, v: &Vector<T>) -> Vector<T> { let (m, unit) = matrices(ch); act(&m[pair], unit, v) }
fn matrices(ch: Channel) -> (&'static [[[i64; 3]; 3]; 6], i64) { if ch == Channel::Gg { (&PAIRS, 12) } else { (&PAIRS_Q, 18) } }
fn act<T: Real>(m: &[[i64; 3]; 3], unit: i64, v: &Vector<T>) -> Vector<T> { std::array::from_fn(|r| (0..3).fold(C::ZERO, |s, c| if m[r][c] == 0 { s } else { s + v[c].scale(T::ratio(m[r][c], unit)) })) }

/// Which of the two forms.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Form { Mixing, Charges }

/// Everything the soft anomalous dimensions need from an event and a scale.
pub struct Soft<T> { ch: Channel, form: Form, k: Constants<T>, w: [C<T>; 6], fun: Functions<T>, log_s: C<T>, direct: C<T>, ratio: T, cut: Cut, fault: Fault }
impl<T: Real> Soft<T> {
    /// `exchanged`: the legs 1 and 2 have changed places.
    pub fn new(ev: &Event<T>, l_mu: T, path: &Path, form: Form, fault: Fault, exchanged: bool) -> Self {
        let k = path.constants::<T>();
        let (a, b) = if exchanged { (1, 0) } else { (0, 1) };
        let leg = |i: usize| &ev.sum[1usize << i];
        let ln = |i: usize, j: usize| mdot(leg(i), leg(j)).abs().mul_pow2(1).ln();
        // cosh(eta) - 1 from the difference of the two momenta.
        let d: [T; 4] = std::array::from_fn(|m| leg(2)[m] - leg(3)[m]);
        let w1 = -mdot(&d, &d).half();
        let charges = form == Form::Charges;
        // tanh(eta/2) from cosh alone, or from cosh and sinh.
        let mut eta = if charges { let sinh = (w1 * (w1 + T::int(2))).sqrt(); log_ratio((sinh + w1) / (sinh + w1 + T::int(2))) } else { log_ratio((w1 / (w1 + T::int(2))).sqrt()) };
        if path.cut == Cut::Eta { eta = cut(eta); }
        let fun = functions(eta, &k, charges);
        let (direct, cross) = (ln(a, 2) + ln(b, 3), ln(a, 3) + ln(b, 2));
        let s = ev.square[3].ln();
        let mut w = dipoles(ev, l_mu, k.pi, path.cut == Cut::Dipole);
        if exchanged { w.swap(1, 3); w.swap(2, 4); }
        Soft { ch: ev.channel, form, k, w, fun, log_s: C::new(s - l_mu, -k.pi), direct: C::new(direct - s, k.pi), ratio: direct - cross, cut: path.cut, fault }
    }

    /// Gluon channel, basis singlet, antisymmetric and symmetric octet (Chen et al., eq. 8).
    fn mixing(&self, v: &Vector<T>, cusp: T, heavy: C<T>, rest: T, three: C<T>) -> Vector<T> {
        let q = T::ratio;
        let (sum, dif) = (v[0] + v[1], v[0] - v[1]);
        let u = [v[2] + sum.scale(q(1, 6)), dif.half_c(), sum.half_c()];
        let diagonal = self.log_s.scale(cusp * T::int(3)) + heavy.scale(q(4, 3)) + C::real(rest);
        let octet = (self.direct.scale(cusp) - heavy).scale(q(3, 2)) - C::real(cusp * self.ratio * q(3, 4)) + diagonal;
        let c = C::real(cusp * self.ratio);
        let w = three.scale(self.ratio);
        let x = u[0] * diagonal + u[1] * (w.scale(q(3, 2)) + c.half_c());
        let y = u[1] * octet + u[0] * (c - w.scale(T::int(3))) + u[2] * c.scale(q(5, 12));
        let z = u[2] * octet + u[1] * c.scale(q(3, 4));
        [z + y, z - y, x - z.scale(q(1, 3))]
    }
    /// Either channel: dipoles with weights `w`, minus `extra` T_3.T_4, plus the three-parton term, plus `rest`.
    fn charges(&self, v: &Vector<T>, cusp: T, extra: C<T>, rest: T, three: C<T>) -> Vector<T> {
        let (m, unit) = matrices(self.ch);
        let mut out = times(v, rest);
        for (i, m) in m.iter().enumerate() {
            let f = self.w[i].scale(cusp) - if i == 5 { extra } else { C::ZERO };
            out = add(&out, &act(m, unit, v).map(|x| x * f));
        }
        if self.ch == Channel::Gg {
            // The sum over both orders of the tops and both gluons is 2 i f T_1 T_3 T_4 ln((13)(24)/((14)(23))); the weights hold minus these logarithms.
            let l = (self.w[2] + self.w[3] - self.w[1] - self.w[4]).re;
            out = add(&out, &act(&TRIPLE, 8, v).map(|x| x * three.scale(l.mul_pow2(1))));
        }
        out
    }
    pub fn gamma0(&self, nl: i64, v: &Vector<T>) -> Vector<T> {
        let n = numbers(self.ch, nl, &self.k);
        let four = T::int(4);
        if self.form == Form::Mixing && self.ch == Channel::Gg { self.mixing(v, four, self.fun.b_coth.scale(four), n.rest0, C::ZERO) } else { self.charges(v, four, C::ZERO, n.rest0, C::ZERO) }
    }
    pub fn gamma1(&self, nl: i64, v: &Vector<T>) -> Vector<T> {
        let n = numbers(self.ch, nl, &self.k);
        let mixing = self.form == Form::Mixing && self.ch == Channel::Gg;
        let part = |x: T| if self.cut == Cut::Gamma1 { cut(x) } else { x };
        let rest = if mixing { part(n.rest1[0] + n.rest1[1]) } else { part(n.rest1[0]) + part(n.rest1[1]) };
        // Without light flavours, and so without meaning for q qbar.
        let (f, g) = if self.ch == Channel::Gg { (self.fun.f, self.fun.g) } else { (C::ZERO, C::ZERO) };
        if mixing {
            let heavy = self.fun.b_coth.scale(n.cusp1) + f.scale(T::int(24));
            let sign = if self.fault == Fault::ThreeParton { -4 } else { 4 };
            self.mixing(v, n.cusp1, if self.cut == Cut::Cusp { cut_c(heavy) } else { heavy }, rest, g.scale(T::int(sign)))
        } else { self.charges(v, n.cusp1, if self.cut == Cut::Cusp { cut_c(f) } else { f }.scale(T::int(24)), rest, g.scale(T::int(4))) }
    }

    /// Orders e^-4 to e^-1 of Z2 B + Z1 H1; without `hard` the first term alone.
    pub fn poles(&self, nl: i64, b: &Vector<T>, hard: Option<&[Vector<T>; 2]>) -> [Vector<T>; 4] {
        let n = numbers(self.ch, nl, &self.k);
        let c = casimir::<T>(self.ch);
        let q = T::ratio;
        let (g, prime) = (self.gamma0(nl, b), c * T::int(-8));
        let gg = self.gamma0(nl, &g);
        let mut p = [
            times(b, prime * prime * q(1, 32)),
            times(&sub(&g, &times(b, n.b0 * q(3, 2))), prime * q(1, 8)),
            sub(&sub(&times(&gg, q(1, 8)), &times(&g, n.b0 * q(1, 4))), &times(b, c * n.cusp1 * q(1, 8))),
            times(&self.gamma1(nl, b), q(1, 4)),
        ];
        if let Some(h) = hard {
            p[2] = add(&p[2], &times(&h[0], prime * q(1, 4)));
            p[3] = add(&p[3], &add(&times(&self.gamma0(nl, &h[0]), q(1, 2)), &times(&h[1], prime * q(1, 4))));
        }
        p
    }

    /// The coefficient of n_l of these poles from their values at n_l = 0, 1, 2.
    pub fn light_polynomial(&self, b: &Vector<T>, h0: &[Vector<T>; 2], light: &[Vector<T>; 2]) -> [Vector<T>; 4] {
        let p: [_; 3] = std::array::from_fn(|n| self.poles(n as i64, b, Some(&std::array::from_fn(|o| add(&h0[o], &times(&light[o], T::int(n as i64)))))));
        std::array::from_fn(|o| add(&times(&sub(&p[1][o], &p[0][o]), T::int(2)), &times(&sub(&p[0][o], &p[2][o]), T::ratio(1, 2))))
    }

    /// The coefficient of n_l of these poles written out, e^-4 to e^-1. `h0`: finite hard amplitude without light flavours; `light`: e^0 and
    /// e^1 of the hard amplitude of one flavour. Without `h0` its term is left out.
    pub fn light_poles(&self, b: &Vector<T>, h0: Option<&Vector<T>>, light: &[Vector<T>; 2]) -> [Vector<T>; 4] {
        let q = T::ratio;
        let c = casimir::<T>(self.ch);
        // b0 = 11 + n_l bl, Gamma0 = G + n_l g, cusp1 = ... + n_l cl
        let (bl, g, cl) = (q(-2, 3), if self.ch == Channel::Gg { q(4, 3) } else { T::ZERO }, q(-40, 9));
        let gb = self.gamma0(0, b);
        let double = sub(&add(&times(&gb, (g - bl) * q(1, 4)), &times(b, -(c * cl * q(1, 8)) - T::int(11) * g * q(1, 4))), &times(&light[0], c.mul_pow2(1)));
        // The whole cusp part has one factor; the functions beside b coth b have no light flavours.
        let (n0, n1) = (numbers::<T>(self.ch, 0, &self.k), numbers::<T>(self.ch, 1, &self.k));
        let part = |x: T| if self.cut == Cut::Gamma1 { cut(x) } else { x };
        let (beams, tops) = (n1.rest1[0] - n0.rest1[0], n1.rest1[1] - n0.rest1[1]);
        let rest = if self.form == Form::Mixing { part(beams + tops) } else { part(beams) + part(tops) };
        let gamma1 = add(&times(&sub(&gb, &times(b, n0.rest0)), cl * q(1, 4)), &times(b, rest));
        let mut single = add(&sub(&times(&gamma1, q(1, 4)), &times(&light[1], c.mul_pow2(1))), &self.gamma0(0, &light[0]).map(|x| x.half_c()));
        if let Some(h) = h0 { single = add(&single, &times(h, g.half())); }
        [[C::ZERO; 3], times(b, c * (bl * q(3, 2) - g)), double, single]
    }
}

/// The one-loop amplitude at a second scale, mu'^2 = mu^2 e^l, from the running of the coupling, orders e^-2 to e^1; and the poles of the
/// two-loop amplitude there. Both are coefficients of alpha_s(mu')/(4 pi). `one`: renormalised, e^-2 to e^1. `two`: e^-4 to e^-1.
pub fn at_scale<T: Real>(l: T, b0: T, b: &Vector<T>, one: &[Vector<T>; 4], two: &[Vector<T>; 4]) -> ([Vector<T>; 4], [Vector<T>; 4]) {
    // With r = (mu'^2/mu^2)^e: M1' + b0/e B = r (M1 + b0/e B), and the same for M2 with its counterterm b0^2/e^2; b1/e drops out of the poles.
    let r = exp_e(C::real(l), 6);
    let shift = |x: &[Vector<T>; 4], at: usize, f: T| -> [Vector<T>; 4] { let mut y = *x; y[at] = add(&y[at], &times(b, f)); y };
    let series = |x: &[Vector<T>; 4], twice: bool| -> [Vector<T>; 4] { std::array::from_fn(|n| (0..=n).fold([C::ZERO; 3], |s, j| add(&s, &x[n - j].map(|z| z * r[j].scale(T::int(if twice { 1 << j } else { 1 })))))) };
    let x1 = shift(one, 1, b0);
    // x1/e as orders e^-4 to e^-1: the first entry vanishes.
    let over = |x: &[Vector<T>; 4]| -> [Vector<T>; 4] { [[C::ZERO; 3], x[0], x[1], x[2]] };
    let two_b0 = b0.mul_pow2(1);
    let b2 = b0 * b0;
    let sum = |x: &[Vector<T>; 4], y: &[Vector<T>; 4], f: T| -> [Vector<T>; 4] { std::array::from_fn(|i| add(&x[i], &times(&y[i], f))) };
    let x2 = shift(&sum(two, &over(&x1), two_b0), 2, -b2);
    let y1 = series(&x1, false);
    let y2 = shift(&sum(&series(&x2, true), &over(&y1), -two_b0), 2, b2);
    (shift(&y1, 1, -b0), y2)
}
/// Renormalised one-loop amplitude e^-2 to e^1 from the hard one.
pub fn with_poles<T: Real>(s: &Soft<T>, nl: i64, b: &Vector<T>, hard: &[Vector<T>; 2]) -> [Vector<T>; 4] {
    [times(b, casimir::<T>(s.ch) * T::int(-2)), s.gamma0(nl, b).map(|x| x.half_c()), hard[0], hard[1]]
}

fn worse(a: f64, b: f64) -> f64 { if b > a || b.is_nan() { b } else { a } }
/// Largest entry of `x - y` over the largest of `size` up to this order, for the worst order. [order][helicity]
fn miss<T: Real>(x: &[Vec<Vector<T>>], y: &[Vec<Vector<T>>], size: &[Vec<Vector<T>>]) -> f64 {
    let top = |v: &[Vector<T>]| v.iter().flatten().map(|z| z.abs_f64()).fold(0.0, worse);
    let (mut all, mut m) = (0f64, 0f64);
    for ((x, y), s) in x.iter().zip(y).zip(size) {
        all = worse(all, top(s));
        let d: Vec<Vector<T>> = x.iter().zip(y).map(|(a, b)| sub(a, b)).collect();
        m = worse(m, top(&d) / all);
    }
    m
}
/// By order instead of by helicity.
fn by_order<T: Real>(x: &[[Vector<T>; 4]]) -> Vec<Vec<Vector<T>>> { (0..4).map(|o| x.iter().map(|h| h[o]).collect()).collect() }

/// What the relations use: tree, hard one-loop amplitude at n_l = 0 and that of one flavour (e^0, e^1), single one-loop pole from
/// `amplitude::infrared` for `n_light`, and the poles e^-2, e^-1 of the two-loop amplitude with two light loops.
pub struct Input<T> { pub tree: Vec<Vector<T>>, pub hard: Vec<[Vector<T>; 2]>, pub light: Vec<[Vector<T>; 2]>, pub single: Vec<Vector<T>>, pub squared: Vec<[Vector<T>; 2]>, pub n_light: i64 }
impl<T: Real> Input<T> {
    pub fn at(&self, h: usize, nl: i64) -> [Vector<T>; 2] { std::array::from_fn(|o| add(&self.hard[h][o], &times(&self.light[h][o], T::int(nl)))) }
}

/// Exact relations of the pole operator at this event. `other`: a path with constants from series.
pub fn relations<T: Real>(ev: &Event<T>, scale: &Scale<T>, path: &Path, other: &Path, fault: Fault, x: &Input<T>) -> Vec<(&'static str, f64)> {
    let a = Soft::new(ev, scale.l_mu, path, Form::Mixing, fault, false);
    let b = Soft::new(ev, scale.l_mu, other, Form::Charges, fault, false);
    let (n, nl) = (x.tree.len(), x.n_light);
    let per = |f: &dyn Fn(usize) -> Vector<T>| -> Vec<Vector<T>> { (0..n).map(f).collect() };
    let rows = |f: &dyn Fn(usize) -> [Vector<T>; 4]| -> Vec<Vec<Vector<T>>> { by_order(&(0..n).map(f).collect::<Vec<_>>()) };
    let same = |x: Vec<Vector<T>>, y: Vec<Vector<T>>| { let x = [x]; miss(&x, &[y], &x) };
    let mut out = vec![];
    // The dipoles of the one-loop program act on the tree; the one-loop amplitude brings the third colour structure.
    out.push(("soft_matrix_gamma0", worse(same(per(&|h| a.gamma0(nl, &x.tree[h])), per(&|h| times(&x.single[h], T::int(2)))), same(per(&|h| a.gamma0(nl, &x.at(h, nl)[0])), per(&|h| b.gamma0(nl, &x.at(h, nl)[0]))))));
    if ev.channel == Channel::Gg {
        out.push(("soft_matrix_gamma1", worse(same(per(&|h| a.gamma1(nl, &x.tree[h])), per(&|h| b.gamma1(nl, &x.tree[h]))), same(per(&|h| a.gamma1(nl, &x.at(h, nl)[0])), per(&|h| b.gamma1(nl, &x.at(h, nl)[0]))))));
        // Gluons exchanged: the ordered structures change places, and the legs 1 and 2 of the operator.
        let e = Soft::new(ev, scale.l_mu, path, Form::Mixing, fault, true);
        let turn = |v: Vector<T>| [v[1], v[0], v[2]];
        let p = rows(&|h| a.poles(nl, &x.tree[h], Some(&x.at(h, nl))));
        out.push(("exchange_of_gluons", miss(&rows(&|h| e.poles(nl, &turn(x.tree[h]), Some(&x.at(h, nl).map(turn))).map(turn)), &p, &p)));
    }
    // The polynomial in n_l from n_l = 0, 1, 2.
    let p: [Vec<[Vector<T>; 4]>; 3] = std::array::from_fn(|n| (0..x.tree.len()).map(|h| a.poles(n as i64, &x.tree[h], Some(&x.at(h, n as i64)))).collect());
    let second = |h: usize, o: usize| times(&add(&sub(&p[2][h][o], &times(&p[1][h][o], T::int(2))), &p[0][h][o]), T::ratio(1, 2));
    let size = by_order(&p[1]);
    out.push(("light_flavours_first_power", miss(&rows(&|h| std::array::from_fn(|o| sub(&sub(&p[1][h][o], &p[0][h][o]), &second(h, o)))), &rows(&|h| b.light_poles(&x.tree[h], Some(&x.hard[h][0]), &x.light[h])), &size)));
    let zero = [C::ZERO; 3];
    out.push(("light_flavours_second_power", miss(&rows(&|h| std::array::from_fn(|o| second(h, o))), &rows(&|h| [zero, zero, x.squared[h][0], x.squared[h][1]]), &size)));
    // A second scale, mu'^2 = 3 mu^2, from the running of the coupling.
    let l = T::int(3).ln();
    let s = Soft::new(ev, scale.l_mu + l, path, Form::Mixing, fault, false);
    let b0 = numbers(ev.channel, nl, &a.k).b0;
    let runs: Vec<_> = (0..n).map(|h| { let hard = x.at(h, nl); at_scale(l, b0, &x.tree[h], &with_poles(&a, nl, &x.tree[h], &hard), &a.poles(nl, &x.tree[h], Some(&hard))) }).collect();
    let new = rows(&|h| s.poles(nl, &x.tree[h], Some(&[runs[h].0[2], runs[h].0[3]])));
    out.push(("second_scale_from_running", miss(&rows(&|h| runs[h].1), &new, &new)));
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fl::Fl;
    use crate::num::{Dd, Wide, Q256};

    type M = Vec<C<f64>>;
    /// Gell-Mann matrices over two, and f^abc from their commutators.
    fn generators() -> (Vec<[[C<f64>; 3]; 3]>, Vec<f64>) {
        let (o, r, i) = (C::ZERO, C::new(0.5, 0.0), C::new(0.0, 0.5));
        let e = 0.5 / 3f64.sqrt();
        let t = vec![
            [[o, r, o], [r, o, o], [o, o, o]], [[o, -i, o], [i, o, o], [o, o, o]], [[r, o, o], [o, -r, o], [o, o, o]], [[o, o, r], [o, o, o], [r, o, o]],
            [[o, o, -i], [o, o, o], [i, o, o]], [[o, o, o], [o, o, r], [o, r, o]], [[o, o, o], [o, o, -i], [o, i, o]],
            [[C::real(e), o, o], [o, C::real(e), o], [o, o, C::real(-2.0 * e)]],
        ];
        let mut f = vec![0.0; 512];
        for a in 0..8 { for b in 0..8 { for c in 0..8 {
            // f^abc = -2 i tr([T^a, T^b] T^c)
            let mut s = C::<f64>::ZERO;
            for x in 0..3 { for y in 0..3 { for z in 0..3 { s += t[a][x][y] * t[b][y][z] * t[c][z][x] - t[b][x][y] * t[a][y][z] * t[c][z][x]; } } }
            f[64 * a + 8 * b + c] = 2.0 * s.im;
        } } }
        (t, f)
    }
    /// The charge of a leg on M^{ab}_{ij}: gluons -i f, top T, antitop -T transposed. Index 72 a + 9 b + 3 i + j.
    fn charge(leg: usize, c: usize, m: &M, t: &[[[C<f64>; 3]; 3]], f: &[f64]) -> M {
        let mut r = vec![C::ZERO; 576];
        for a in 0..8 { for b in 0..8 { for i in 0..3 { for j in 0..3 {
            let mut s = C::ZERO;
            let at = |a: usize, b: usize, i: usize, j: usize| m[72 * a + 9 * b + 3 * i + j];
            match leg {
                0 => for x in 0..8 { s += at(x, b, i, j) * C::new(0.0, -f[64 * c + 8 * a + x]); },
                1 => for x in 0..8 { s += at(a, x, i, j) * C::new(0.0, -f[64 * c + 8 * b + x]); },
                2 => for x in 0..3 { s += t[c][i][x] * at(a, b, x, j); },
                _ => for x in 0..3 { s += -(at(a, b, i, x) * t[c][x][j]); },
            }
            r[72 * a + 9 * b + 3 * i + j] = s;
        } } } }
        r
    }
    /// The integer matrices against explicit SU(3) generators.
    #[test]
    fn colour_matrices() {
        let (t, f) = generators();
        let mut basis: Vec<M> = vec![vec![C::ZERO; 576]; 3];
        for a in 0..8 { for b in 0..8 { for i in 0..3 { for j in 0..3 {
            let n = 72 * a + 9 * b + 3 * i + j;
            for x in 0..3 { basis[0][n] += t[a][i][x] * t[b][x][j]; basis[1][n] += t[b][i][x] * t[a][x][j]; }
            if a == b && i == j { basis[2][n] = C::one(); }
        } } } }
        let compare = |got: M, want: [f64; 3], what: &str| {
            let d = (0..576).map(|n| (got[n] - (0..3).fold(C::ZERO, |s, k| s + basis[k][n].scale(want[k]))).abs_f64()).fold(0.0, f64::max);
            assert!(d < 1e-13, "{what}: {d}");
        };
        let plus = |a: M, b: M, k: f64| -> M { a.iter().zip(b).map(|(x, y)| *x + y.scale(k)).collect() };
        for col in 0..3 {
            for (p, (i, j)) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)].into_iter().enumerate() {
                let mut s = vec![C::ZERO; 576];
                for c in 0..8 { s = plus(s, charge(i, c, &charge(j, c, &basis[col], &t, &f), &t, &f), 1.0); }
                compare(s, std::array::from_fn(|r| PAIRS[p][r][col] as f64 / 12.0), "pair");
            }
            let mut s = vec![C::ZERO; 576];
            for a in 0..8 { for b in 0..8 { for c in 0..8 { let g = f[64 * a + 8 * b + c]; if g.abs() > 1e-9 {
                let v = charge(0, a, &charge(2, b, &charge(3, c, &basis[col], &t, &f), &t, &f), &t, &f);
                s = plus(s, v.into_iter().map(|z| z.mul_i(1)).collect(), g);
            } } } }
            compare(s, std::array::from_fn(|r| TRIPLE[r][col] as f64 / 8.0), "triple");
        }
    }
    /// Colour conservation for q qbar: the charges of all legs add up to nothing, T_i.T_i = 4/3.
    #[test]
    fn quark_matrices() {
        for of in [[0, 1, 2], [0, 3, 4], [1, 3, 5], [2, 4, 5]] { for r in 0..2 { for c in 0..2 { let s: i64 = of.iter().map(|p: &usize| PAIRS_Q[*p][r][c]).sum(); assert_eq!(s, if r == c { -24 } else { 0 }); } } }
    }

    /// Both ways of the functions in every type, over the whole range of eta; and the values of mpmath with 120 digits that the repository holds.
    #[test]
    fn functions_two_ways() {
        fn one<T: Real>(eta: &str) -> f64 {
            let e = T::parse(eta).unwrap();
            let (x, y) = (functions(e, &Constants::<T>::literal(), false), functions(e, &Constants::series(), true));
            [(x.b_coth, y.b_coth), (x.f, y.f), (x.g, y.g)].iter().map(|(a, b)| (*a - *b).abs_f64() / a.abs_f64()).fold(0.0, f64::max)
        }
        for eta in ["1e-6", "1e-4", "0.01", "0.2", "0.2499", "0.2501", "0.7", "1.4999", "1.5001", "3", "9", "20"] {
            let loss = eta.parse::<f64>().unwrap().recip().max(1.0).powi(2) * 1e3;
            let m = [(one::<Dd>(eta), Dd::BITS), (one::<Q256>(eta), Q256::BITS), (one::<Fl<8>>(eta), Fl::<8>::BITS), (one::<Wide>(eta), Wide::BITS)];
            println!("{eta}: {:?}", m.map(|x| format!("{:.0e}", x.0)));
            for (m, bits) in m { assert!(m < loss * 0.5f64.powi(bits as i32), "{eta} {bits} {m}"); }
        }
        for (eta, want) in [("1e-6", [32.48198022583574, -6.003932626797373e7, -9.869594176422314e6, 8.245024076841109e7]), ("0.025", [30.56218727675659, -2398.5169863051323, -384.64181842227696, 753.197384642766]),
            ("0.4", [13.359234296237412, -154.1430796497136, -15.76872078437056, 5.76472480635092]), ("2.3", [59.91765509572714, -89.57014023491233, -0.1172947162462014, -0.22870847856718361]), ("20", [552.653870135074, -86.81066691971596, 3.1546182533406284e-15, -1.0410346844251375e-15])] {
            let k = Constants::<Q256>::literal();
            let x = functions(<Q256 as Real>::parse(eta).unwrap(), &k, false);
            let cusp = x.b_coth.scale(numbers(Channel::Gg, 5, &k).cusp1) + x.f.scale(Q256::int(24));
            for (got, want) in [cusp.re, cusp.im, x.g.re, x.g.im].iter().zip(want) { assert!((Real::to_f64(*got) / want - 1.0).abs() < 1e-15, "{eta}: {} {want}", Real::to_f64(*got)); }
        }
    }

    /// The constants and functions that all evaluations share, against long decimals from an own mpmath program written from the formulas of
    /// arXiv:0904.1021 and arXiv:0907.4791. No relation of `relations` sees a common change of these numbers.
    #[test]
    fn constants_of_the_literature() {
        fn close<T: Real>(got: T, want: &str, what: &str, bits: i32) {
            let want = <T as Real>::parse(want).unwrap();
            let (d, size) = (Real::to_f64((got - want).abs()), Real::to_f64(want.abs()));
            assert!(d <= size * 0.5f64.powi(bits), "{what}: {d:.1e} of {size:.1e}");
        }
        for (ch, nl, want) in [
            (Channel::Gg, 0, ["11.0000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000", "49.8549157289758988579953693338287287920785357043701708276799358284531540436565123613262397184591244060372296782372407570222439408452131464228908626214", "-27.3333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333", "-309.493636407604994251763358520283471177343133329426676698264714202606664878414804413601414442493189490005878601189692849412125648038764623633666252736", "-72.9390418730748822767854469468047047605842756273895253209259375422096946433707020344015742467775608020613459537646640307547357930844959247380325156192"]),
            (Channel::Gg, 5, ["7.66666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666667", "27.6326935067536766357731471116065065698563134821479486054577136062309318214342901391040174962369021838150074560150185348000217186229909242006686403992", "-20.6666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666667", "-173.503428855680634092322772964315086072833242464673756564086989901117925397589933001385103565999474707197076091547547774115811252889975890503479422774", "-43.3094122434452526471558173171750751309546459977598956912963079125800650137410724047719446171479311724317163241350344011251061634548662951084028859895"]),
            (Channel::Qqbar, 0, ["11.0000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000", "49.8549157289758988579953693338287287920785357043701708276799358284531540436565123613262397184591244060372296782372407570222439408452131464228908626214", "-13.3333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333", "0", "-72.9390418730748822767854469468047047605842756273895253209259375422096946433707020344015742467775608020613459537646640307547357930844959247380325156192"]),
            (Channel::Qqbar, 5, ["7.66666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666666667", "27.6326935067536766357731471116065065698563134821479486054577136062309318214342901391040174962369021838150074560150185348000217186229909242006686403992", "-13.3333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333", "75.9636738813848037380298365426594371446040961309467237717136515486322979761841220676622027819589975735388806044277571835555314237522323064437015106676", "-43.3094122434452526471558173171750751309546459977598956912963079125800650137410724047719446171479311724317163241350344011251061634548662951084028859895"]),
        ] {
            fn all<T: Real>(ch: Channel, nl: i64, want: &[&str; 5]) {
                let n = numbers::<T>(ch, nl, &Constants::literal());
                for (i, x) in [n.b0, n.cusp1, n.rest0, n.rest1[0], n.rest1[1]].into_iter().enumerate() { close(x, want[i], &format!("{ch:?} {nl} number {i}"), (T::BITS as i32 - 12).min(480)); }
            }
            all::<Dd>(ch, nl, &want);
            all::<Q256>(ch, nl, &want);
            all::<Fl<8>>(ch, nl, &want);
        }
        for (eta, want) in [
            ("0.025", ["1.00020832465329444522153266441826334017873251720266043850990336888940470717298299421436645214590210219443216987512219924392043985595666987100792970320", "-125.689884991605788331529579898099022470630933324428907476920474365152308881309191360025161463263119417144205313933793314536108918518550255272683349042", "0.121822383279522117954839157021907086472719281923948013393841735322736648638926065176354163286760341140420847297745052384722218747593679031106510188322", "44.7763784402928881527488199100630211204542161166452735792842242598408970927431527029490417205131867677747463064532304438929867650662972586365180581442", "-384.641818422276963939520137209092002051248271435419120602355260134688557450694257556544179492837557098339043293885968304080453839144440909844869328467", "753.197384642765989780379020580373196587519757511703896607446917489172677519737138294604685500860259281608491754668709355109384035876063040577275034384"]),
            ("0.7", ["1.15823514506184058329925699656384631054789158271466353855061016202100875871473476626130086450741316203125546438267926074813018397033735135726196593754", "-5.19814717550826694893921824967477008131933039667629538219129052085080004076826544979459937465323521058256383644780034936803226528737276570330356176365", "-0.842377242902963404158436037586617651865429144608458223965471799734766875744073915970267244829704917427486004925075948614961358351935820948707060336718", "1.59701973384320697262451266672024248624713558578195089263867864430993347548374961597795636447585880607249125168312020289838433035316424102320955825355", "-6.15559396817010090510876663546332506641057687779513786475405685423762800672304635187504560907006852797628878617614976873462976374003444281553087175699", "0.0645859172454119707270202498811220375090213527111564945603281726699084738489970909255310730605410494342614823219144309982882160588079114032554088705479"]),
            ("2.3", ["2.34670794501659062112879408166855803765572252338743834307708513652891904665326485249490389326883484554790747078349907185104284567765507341543969993585", "-3.20539149573257458133229387092485726250065068949329164001822818155601947047423387365230471556598437604856929054460266529788412876342731963045152765799", "-0.205341929115836036016682416565062482063305328956083629036684112670546888162946246840491285051442798911572613226934326078662098418271769933273130005294", "-0.0415224776741398823444648667648786568416290070122029396343508254772547207868413179534425607414630709777896771665568557544282660942788021638747099511523", "-0.117294716246201399376110301708372416130258443358847840017573405327731645290329435624741444001522506373438107661128054294360722287219959180715130520573", "-0.228708478567183614105756780251287824086126921302648203753997862477265433856743585291768239736402897860624799251453339541581829915528974526380036041730"]),
        ] {
            fn all<T: Real>(eta: &str, want: &[&str; 6]) {
                let x = functions(<T as Real>::parse(eta).unwrap(), &Constants::<T>::literal(), false);
                for (i, x) in [x.b_coth.re, x.b_coth.im, x.f.re, x.f.im, x.g.re, x.g.im].into_iter().enumerate() { close(x, want[i], &format!("eta {eta} function {i}"), (T::BITS as i32 - 28).min(480)); }
            }
            all::<Dd>(eta, &want);
            all::<Q256>(eta, &want);
            all::<Fl<8>>(eta, &want);
        }
    }
}
