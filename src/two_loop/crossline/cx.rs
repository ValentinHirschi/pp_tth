//! Complex scalars, the complex Gamma function, Laurent extraction on a
//! circle, and hyper-dual jets used for endpoint derivatives.

use num_complex::Complex64;
use std::ops::{Add, Div, Mul, Neg, Sub};

pub type C = Complex64;

pub const fn c(re: f64, im: f64) -> C {
    C::new(re, im)
}

pub const I: C = C::new(0.0, 1.0);

const LANCZOS_G: f64 = 7.0;
const LANCZOS: [f64; 9] = [
    0.999_999_999_999_809_9,
    676.520_368_121_885_1,
    -1_259.139_216_722_402_8,
    771.323_428_777_653_1,
    -176.615_029_162_140_6,
    12.507_343_278_686_905,
    -0.138_571_095_265_720_12,
    9.984_369_578_019_572e-6,
    1.505_632_735_149_311_6e-7,
];

/// Γ(z) for complex z (Lanczos g = 7 with reflection), relative accuracy
/// about 1e-15 away from the poles.
pub fn gamma(z: C) -> C {
    if z.re < 0.5 {
        let pi = std::f64::consts::PI;
        return pi / ((pi * z).sin() * gamma(1.0 - z));
    }
    let z = z - 1.0;
    let mut x = C::new(LANCZOS[0], 0.0);
    for (k, &a) in LANCZOS.iter().enumerate().skip(1) {
        x += a / (z + k as f64);
    }
    let t = z + LANCZOS_G + 0.5;
    (2.0 * std::f64::consts::PI).sqrt() * t.powc(z + 0.5) * (-t).exp() * x
}

/// K points ρ exp(2πi(k+1/2)/K) on a circle around ε = 0.
pub fn circle(k: usize, rho: f64) -> Vec<C> {
    (0..k)
        .map(|j| {
            let phi = 2.0 * std::f64::consts::PI * (j as f64 + 0.5) / k as f64;
            rho * C::new(phi.cos(), phi.sin())
        })
        .collect()
}

/// Laurent coefficients c_n, n = nmin..=nmax, from values on a circle.
pub fn laurent(eps: &[C], vals: &[C], nmin: i32, nmax: i32) -> Vec<C> {
    (nmin..=nmax)
        .map(|n| {
            eps.iter()
                .zip(vals)
                .map(|(e, v)| v * e.powi(-n))
                .sum::<C>()
                / eps.len() as f64
        })
        .collect()
}

/// Laurent series a[k] ε^(lo + k).
#[derive(Clone, Debug, PartialEq)]
pub struct Series {
    pub lo: i32,
    pub c: Vec<C>,
}

impl Series {
    pub fn from_fn(f: impl Fn(C) -> C, lo: i32, hi: i32, k: usize, rho: f64) -> Self {
        let e = circle(k, rho);
        let v: Vec<C> = e.iter().map(|&x| f(x)).collect();
        Series { lo, c: laurent(&e, &v, lo, hi) }
    }
    pub fn hi(&self) -> i32 {
        self.lo + self.c.len() as i32 - 1
    }
    pub fn get(&self, n: i32) -> C {
        if n < self.lo || n > self.hi() {
            C::new(0.0, 0.0)
        } else {
            self.c[(n - self.lo) as usize]
        }
    }
    /// Product truncated at order `hi`.
    pub fn mul(&self, o: &Series, hi: i32) -> Series {
        let lo = self.lo + o.lo;
        let c = (lo..=hi)
            .map(|n| (self.lo..=self.hi()).map(|i| self.get(i) * o.get(n - i)).sum())
            .collect();
        Series { lo, c }
    }
    pub fn add(&self, o: &Series) -> Series {
        let lo = self.lo.min(o.lo);
        let hi = self.hi().min(o.hi());
        Series { lo, c: (lo..=hi).map(|n| self.get(n) + o.get(n)).collect() }
    }
    pub fn scale(&self, s: C) -> Series {
        Series { lo: self.lo, c: self.c.iter().map(|x| x * s).collect() }
    }
}

/// Principal logarithm with an exactly real negative argument taken on the
/// −i0 side (Feynman prescription for F − i0).
pub fn clog(z: C) -> C {
    if z.im == 0.0 && z.re < 0.0 {
        C::new((-z.re).ln(), -std::f64::consts::PI)
    } else {
        z.ln()
    }
}

/// Number type of the integrand: plain complex numbers or hyper-dual jets.
pub trait Num:
    Copy
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    fn cst(x: C) -> Self;
    fn re(x: f64) -> Self {
        Self::cst(C::new(x, 0.0))
    }
    fn scale(self, s: C) -> Self;
    fn exp(self) -> Self;
    /// `clog` on the value, chain rule on the infinitesimal parts.
    fn log(self) -> Self;
    fn value(self) -> C;
    /// Component-wise real part.
    fn real(self) -> Self;
}

impl Num for C {
    fn cst(x: C) -> Self {
        x
    }
    fn scale(self, s: C) -> Self {
        self * s
    }
    fn exp(self) -> Self {
        Complex64::exp(self)
    }
    fn log(self) -> Self {
        clog(self)
    }
    fn value(self) -> C {
        self
    }
    fn real(self) -> Self {
        C::new(self.re, 0.0)
    }
}

/// Hyper-dual number a + b e1 + c e2 + d e1 e2 with e1² = e2² = 0.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Jet {
    pub a: C,
    pub b: C,
    pub c: C,
    pub d: C,
}

impl Jet {
    pub fn var(x: f64, slot: usize) -> Self {
        let z = C::new(0.0, 0.0);
        let one = C::new(1.0, 0.0);
        match slot {
            1 => Jet { a: C::new(x, 0.0), b: one, c: z, d: z },
            2 => Jet { a: C::new(x, 0.0), b: z, c: one, d: z },
            _ => Jet { a: C::new(x, 0.0), b: z, c: z, d: z },
        }
    }
    /// f(a) with derivatives f1, f2 applied to the infinitesimal parts.
    fn chain(self, f0: C, f1: C, f2: C) -> Self {
        Jet {
            a: f0,
            b: f1 * self.b,
            c: f1 * self.c,
            d: f1 * self.d + f2 * self.b * self.c,
        }
    }
}

impl Add for Jet {
    type Output = Jet;
    fn add(self, o: Jet) -> Jet {
        Jet { a: self.a + o.a, b: self.b + o.b, c: self.c + o.c, d: self.d + o.d }
    }
}
impl Sub for Jet {
    type Output = Jet;
    fn sub(self, o: Jet) -> Jet {
        Jet { a: self.a - o.a, b: self.b - o.b, c: self.c - o.c, d: self.d - o.d }
    }
}
impl Neg for Jet {
    type Output = Jet;
    fn neg(self) -> Jet {
        Jet { a: -self.a, b: -self.b, c: -self.c, d: -self.d }
    }
}
impl Mul for Jet {
    type Output = Jet;
    fn mul(self, o: Jet) -> Jet {
        Jet {
            a: self.a * o.a,
            b: self.a * o.b + self.b * o.a,
            c: self.a * o.c + self.c * o.a,
            d: self.a * o.d + self.b * o.c + self.c * o.b + self.d * o.a,
        }
    }
}
impl Div for Jet {
    type Output = Jet;
    fn div(self, o: Jet) -> Jet {
        let inv = 1.0 / o.a;
        let r = o.chain(inv, -inv * inv, 2.0 * inv * inv * inv);
        self * r
    }
}

impl Num for Jet {
    fn cst(x: C) -> Self {
        let z = C::new(0.0, 0.0);
        Jet { a: x, b: z, c: z, d: z }
    }
    fn scale(self, s: C) -> Self {
        Jet { a: self.a * s, b: self.b * s, c: self.c * s, d: self.d * s }
    }
    fn exp(self) -> Self {
        let e = self.a.exp();
        self.chain(e, e, e)
    }
    fn log(self) -> Self {
        let inv = 1.0 / self.a;
        self.chain(clog(self.a), inv, -inv * inv)
    }
    fn value(self) -> C {
        self.a
    }
    fn real(self) -> Self {
        let r = |x: C| C::new(x.re, 0.0);
        Jet { a: r(self.a), b: r(self.b), c: r(self.c), d: r(self.d) }
    }
}

/// Bivariate truncated Taylor number Σ c[i][j] δ0^i δ1^j, i, j ≤ 2
/// (derivatives up to second order in each of two variables).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct T2 {
    pub c: [[C; 3]; 3],
}

impl T2 {
    pub fn zero() -> Self {
        T2 { c: [[C::new(0.0, 0.0); 3]; 3] }
    }
    /// x + δ_slot (slot 0 or 1), or the constant x for any other slot.
    pub fn var(x: f64, slot: usize) -> Self {
        let mut t = T2::zero();
        t.c[0][0] = C::new(x, 0.0);
        match slot {
            0 => t.c[1][0] = C::new(1.0, 0.0),
            1 => t.c[0][1] = C::new(1.0, 0.0),
            _ => {}
        }
        t
    }
    /// ∂0^i ∂1^j at the expansion point.
    pub fn deriv(&self, i: usize, j: usize) -> C {
        let f = [1.0, 1.0, 2.0];
        self.c[i][j] * (f[i] * f[j])
    }
    /// f(a + δ) = Σ_n f_n δ^n with δ nilpotent (δ^5 = 0).
    fn compose(self, f: [C; 5]) -> Self {
        let mut d = self;
        d.c[0][0] = C::new(0.0, 0.0);
        let mut out = T2::zero();
        out.c[0][0] = f[0];
        let mut pw = d;
        for fk in f.iter().skip(1) {
            out = out + pw.scale(*fk);
            pw = pw * d;
        }
        out
    }
}

impl Add for T2 {
    type Output = T2;
    fn add(self, o: T2) -> T2 {
        let mut r = self;
        for i in 0..3 {
            for j in 0..3 {
                r.c[i][j] += o.c[i][j];
            }
        }
        r
    }
}
impl Sub for T2 {
    type Output = T2;
    fn sub(self, o: T2) -> T2 {
        self + (-o)
    }
}
impl Neg for T2 {
    type Output = T2;
    fn neg(self) -> T2 {
        self.scale(C::new(-1.0, 0.0))
    }
}
impl Mul for T2 {
    type Output = T2;
    fn mul(self, o: T2) -> T2 {
        let mut r = T2::zero();
        for i in 0..3 {
            for j in 0..3 {
                if self.c[i][j] == C::new(0.0, 0.0) {
                    continue;
                }
                for k in 0..3 - i {
                    for l in 0..3 - j {
                        r.c[i + k][j + l] += self.c[i][j] * o.c[k][l];
                    }
                }
            }
        }
        r
    }
}
impl Div for T2 {
    type Output = T2;
    fn div(self, o: T2) -> T2 {
        let a = o.c[0][0];
        let inv = 1.0 / a;
        let f = [inv, -inv * inv, inv * inv * inv, -inv * inv * inv * inv, inv * inv * inv * inv * inv];
        self * o.compose(f)
    }
}

impl Num for T2 {
    fn cst(x: C) -> Self {
        let mut t = T2::zero();
        t.c[0][0] = x;
        t
    }
    fn scale(self, s: C) -> Self {
        let mut r = self;
        for row in r.c.iter_mut() {
            for x in row.iter_mut() {
                *x *= s;
            }
        }
        r
    }
    fn exp(self) -> Self {
        let e = self.c[0][0].exp();
        self.compose([e, e, e / 2.0, e / 6.0, e / 24.0])
    }
    fn log(self) -> Self {
        let a = self.c[0][0];
        let i = 1.0 / a;
        self.compose([clog(a), i, -i * i / 2.0, i * i * i / 3.0, -i * i * i * i / 4.0])
    }
    fn value(self) -> C {
        self.c[0][0]
    }
    fn real(self) -> Self {
        let mut r = self;
        for row in r.c.iter_mut() {
            for x in row.iter_mut() {
                *x = C::new(x.re, 0.0);
            }
        }
        r
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gamma_values() {
        assert!((gamma(c(5.0, 0.0)) - c(24.0, 0.0)).norm() < 1e-12);
        assert!((gamma(c(0.5, 0.0)) - c(std::f64::consts::PI.sqrt(), 0.0)).norm() < 1e-14);
        // Γ(1+i) = 0.49801566811835604 - 0.15494982830181068 i
        let g = gamma(c(1.0, 1.0));
        assert!((g - c(0.498_015_668_118_356, -0.154_949_828_301_810_7)).norm() < 1e-14);
        // reflection: Γ(-0.5) = -2 sqrt(pi)
        assert!((gamma(c(-0.5, 0.0)) + 2.0 * std::f64::consts::PI.sqrt()).norm() < 1e-13);
    }

    #[test]
    fn jet_derivatives() {
        // f(x, y) = exp(x y) ln(1 + x) at x = 0.3, y = 0.7: mixed derivative
        let x = Jet::var(0.3, 1);
        let y = Jet::var(0.7, 2);
        let f = (x * y).exp() * (Jet::re(1.0) + x).log();
        let (xv, yv) = (0.3f64, 0.7f64);
        let fx = yv * (xv * yv).exp() * (1.0 + xv).ln() + (xv * yv).exp() / (1.0 + xv);
        let fy = xv * (xv * yv).exp() * (1.0 + xv).ln();
        let fxy = (xv * yv).exp() * (1.0 + xv * yv) * (1.0 + xv).ln() + xv * (xv * yv).exp() / (1.0 + xv);
        assert!((f.b.re - fx).abs() < 1e-14);
        assert!((f.c.re - fy).abs() < 1e-14);
        assert!((f.d.re - fxy).abs() < 1e-14);
    }

    #[test]
    fn taylor2_derivatives() {
        // analytic mixed derivatives up to ∂x²∂y² at (x, y) = (0.4, 0.6)
        let (x0, y0) = (0.4f64, 0.6f64);
        let x = T2::var(x0, 0);
        let y = T2::var(y0, 1);
        let fact = [1.0, 1.0, 2.0, 6.0, 24.0];
        // e^{xy}
        let e = (x * y).exp();
        let exy = (x0 * y0).exp();
        let want_e = |i: usize, j: usize| -> f64 {
            // ∂x^i ∂y^j e^{xy} for i, j ≤ 2
            let p = x0 * y0;
            exy * match (i, j) {
                (0, 0) => 1.0,
                (1, 0) => y0,
                (0, 1) => x0,
                (1, 1) => 1.0 + p,
                (2, 0) => y0 * y0,
                (0, 2) => x0 * x0,
                (2, 1) => y0 * (2.0 + p),
                (1, 2) => x0 * (2.0 + p),
                _ => 2.0 + 4.0 * p + p * p,
            }
        };
        // 1/(2 + x + y) and ln(1 + x + y)
        let q = T2::re(1.0) / (T2::re(2.0) + x + y);
        let l = (T2::re(1.0) + x + y).log();
        let s0 = 2.0 + x0 + y0;
        let s1 = 1.0 + x0 + y0;
        for i in 0..3 {
            for j in 0..3 {
                let n = i + j;
                let sq = if n % 2 == 0 { 1.0 } else { -1.0 };
                let wq = sq * fact[n] / s0.powi(n as i32 + 1);
                let sg = if n % 2 == 1 { 1.0 } else { -1.0 };
                let wl = if n == 0 { s1.ln() } else { sg * fact[n - 1] / s1.powi(n as i32) };
                assert!((e.deriv(i, j).re - want_e(i, j)).abs() < 1e-13, "exp d{i}{j}");
                assert!((q.deriv(i, j).re - wq).abs() < 1e-13, "inv d{i}{j}");
                assert!((l.deriv(i, j).re - wl).abs() < 1e-13, "log d{i}{j}");
                // Leibniz for the product e·q
                let mut lp = 0.0;
                for a in 0..=i {
                    for b in 0..=j {
                        let c = |n: usize, k: usize| fact[n] / (fact[k] * fact[n - k]);
                        let nq = (i - a) + (j - b);
                        let sqq = if nq % 2 == 0 { 1.0 } else { -1.0 };
                        let wqq = sqq * fact[nq] / s0.powi(nq as i32 + 1);
                        lp += c(i, a) * c(j, b) * want_e(a, b) * wqq;
                    }
                }
                assert!(((e * q).deriv(i, j).re - lp).abs() < 1e-13, "product d{i}{j}");
            }
        }
    }
}
