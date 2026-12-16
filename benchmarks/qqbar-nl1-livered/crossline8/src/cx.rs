//! Adapted verbatim from the project's earlier route-A dressed-box kernel.
//! Complex helpers on numerica's Complex<f64> (no num-complex). Hot-path exp/log use the f64 fields directly.
pub use numerica::domains::float::Complex;
pub type C = Complex<f64>;

#[inline(always)]
pub fn c(re: f64, im: f64) -> C {
    Complex { re, im }
}
#[inline(always)]
pub fn cr(re: f64) -> C {
    Complex { re, im: 0.0 }
}
pub const ZERO: C = Complex { re: 0.0, im: 0.0 };
pub const ONE: C = Complex { re: 1.0, im: 0.0 };
pub const I: C = Complex { re: 0.0, im: 1.0 };

#[inline(always)]
pub fn cexp(z: C) -> C {
    let e = z.re.exp();
    let (s, co) = z.im.sin_cos();
    c(e * co, e * s)
}
/// principal log
#[inline(always)]
pub fn clog(z: C) -> C {
    c(z.re.hypot(z.im).ln(), z.im.atan2(z.re))
}
/// principal log with exactly-real negative values on the -i0 side (secdec.clog)
#[inline(always)]
pub fn clog_m(z: C) -> C {
    if z.im == 0.0 && z.re < 0.0 { c((-z.re).ln(), -std::f64::consts::PI) } else { clog(z) }
}
#[inline(always)]
pub fn cabs(z: C) -> f64 {
    z.re.hypot(z.im)
}
#[inline(always)]
pub fn cmul(a: C, b: C) -> C {
    c(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re)
}
pub fn cinv(a: C) -> C {
    let d = a.re * a.re + a.im * a.im;
    c(a.re / d, -a.im / d)
}
pub fn cpowi(a: C, n: i32) -> C {
    let mut r = ONE;
    let (mut b, mut k) = (if n < 0 { cinv(a) } else { a }, n.unsigned_abs());
    while k > 0 {
        if k & 1 == 1 {
            r = cmul(r, b);
        }
        b = cmul(b, b);
        k >>= 1;
    }
    r
}

const LG: f64 = 7.0;
const LC: [f64; 9] = [
    0.999_999_999_999_809_93,
    676.520_368_121_885_1,
    -1_259.139_216_722_402_8,
    771.323_428_777_653_13,
    -176.615_029_162_140_59,
    12.507_343_278_686_905,
    -0.138_571_095_265_720_12,
    9.984_369_578_019_571_6e-6,
    1.505_632_735_149_311_6e-7,
];

/// complex Gamma (Lanczos g = 7, n = 9, reflection for Re z < 1/2); relative accuracy ~1e-15 near the real axis
pub fn cgamma(z: C) -> C {
    if z.re < 0.5 {
        // Gamma(z) = pi / (sin(pi z) Gamma(1 - z))
        let pz = z * std::f64::consts::PI;
        let s = csin(pz);
        return cr(std::f64::consts::PI) / (s * cgamma(ONE - z));
    }
    let z1 = z - ONE;
    let mut x = cr(LC[0]);
    for (i, &v) in LC.iter().enumerate().skip(1) {
        x += cr(v) / (z1 + cr(i as f64));
    }
    let t = z1 + cr(LG + 0.5);
    let lt = clog(t);
    // sqrt(2 pi) t^(z1+1/2) e^-t x
    cexp(lt * (z1 + cr(0.5)) - t) * x * (2.0 * std::f64::consts::PI).sqrt()
}

pub fn csin(z: C) -> C {
    c(z.re.sin() * z.im.cosh(), z.re.cos() * z.im.sinh())
}

/// eps circle: rho exp(2 pi i (k + 1/2)/K)
pub fn circle(k: usize, rho: f64) -> Vec<C> {
    (0..k).map(|j| {
        let th = 2.0 * std::f64::consts::PI * (j as f64 + 0.5) / k as f64;
        c(rho * th.cos(), rho * th.sin())
    }).collect()
}

/// discrete Cauchy: c_n = mean(v eps^-n)
pub fn laurent(eps: &[C], vals: &[C], nmin: i32, nmax: i32) -> Vec<(i32, C)> {
    (nmin..=nmax).map(|n| {
        let mut s = ZERO;
        for (e, v) in eps.iter().zip(vals) {
            s += *v * cpowi(*e, -n);
        }
        (n, s / cr(eps.len() as f64))
    }).collect()
}

/// b'(eps) = -2(D-2)/(D-1) Gamma(eps) Gamma(1-eps)^2 / Gamma(2-2eps) / (16 pi^2)
pub fn bubble_factor(e: C) -> C {
    let d = cr(4.0) - e * 2.0;
    let g = cgamma(e) * cgamma(ONE - e) * cgamma(ONE - e) / cgamma(cr(2.0) - e * 2.0);
    cr(-2.0) * (d - cr(2.0)) / (d - ONE) * g / cr(16.0 * std::f64::consts::PI * std::f64::consts::PI)
}
