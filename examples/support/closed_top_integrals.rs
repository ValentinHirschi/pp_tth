//! Independent Feynman-parameter contour for timelike all-heavy scalar integrals.
use pp_tth::transport::ClosedTopPoint;
use symbolica::domains::float::Complex;

/// Gauss–Legendre quadrature on the unit interval.
pub fn gauss_rule(n: usize) -> Vec<(f64, f64)> {
    let mut rule = Vec::with_capacity(n);
    for root in 0..n {
        let mut x = (std::f64::consts::PI * (root as f64 + 0.75) / (n as f64 + 0.5)).cos();
        loop {
            let (mut prev, mut curr) = (1.0, x);
            for j in 2..=n {
                let next = ((2 * j - 1) as f64 * x * curr - (j - 1) as f64 * prev) / j as f64;
                (prev, curr) = (curr, next);
            }
            let deriv = n as f64 * (prev - x * curr) / (1. - x * x);
            let step = curr / deriv;
            if step.abs() < 4. * f64::EPSILON {
                rule.push(((1. + x) * 0.5, 1. / ((1. - x * x) * deriv * deriv)));
                break;
            }
            x -= step;
        }
    }
    rule
}

type C = Complex<f64>;
type Spectrum = [C; 5];
const ZERO: C = C { re: 0., im: 0. };
const EULER: f64 = 0.577_215_664_901_532_9;
const ZETA3: f64 = 1.202_056_903_159_594_2;

// F=1+linear*x+quad*x². The deformation x=t−iκ t(1−t) F'(t)/scale
// gives Im F=−κ t(1−t) F'(t)^2/scale exactly for a quadratic F.
pub(super) fn deform(t: f64, linear: f64, quad: f64, scale: f64) -> (C, C, C, C) {
    let k = 1.7 / scale;
    let slope = linear + 2. * quad * t;
    let im = -k * t * (1. - t) * slope;
    let x = C::new(t, im);
    let jac = C::new(1., -k * ((1. - 2. * t) * slope + 2. * quad * t * (1. - t)));
    let f = C::new(1. + linear * t + quad * (t * t - im * im), slope * im);
    let logf = C::new(f.re.hypot(f.im).ln(), f.im.min(-0.0).atan2(f.re));
    (x, jac, f, C::new(-EULER, 0.) - logf)
}

pub fn closed_top_parameter_spectra(point: &ClosedTopPoint, n: usize) -> [Spectrum; 5] {
    let (s, u, h) = (point.s.to_f64(), point.u.to_f64(), point.h.to_f64());
    let rule = gauss_rule(n);
    let zeta2_half = std::f64::consts::PI.powi(2) / 12.;
    let mut result = [[ZERO; 5]; 5];
    for &(t, wt) in &rule {
        for (i, inv) in [s, u, h].iter().copied().enumerate() {
            let (_, dx, _, l) = deform(t, -inv, inv, inv);
            let w = dx * wt;
            let row = &mut result[i + 1];
            row[2] += w * l;
            row[3] += w * (l * l * 0.5 + zeta2_half);
            row[4] += w * (l * l * l / 6. + l * zeta2_half - ZETA3 / 3.);
        }
        for &(z, wz) in &rule {
            // r=x1+x2, z=x2/r; F=1−A*r+[A−h*z*(1−z)]r² and dx1 dx2=r dr dz.
            let a = (1. - z) * s + z * u;
            let (r, dr, f, l) = deform(t, -a, a - h * z * (1. - z), a);
            let weight = -r * dr / f * (wt * wz);
            result[0][2] += weight;
            result[0][3] += weight * l;
            result[0][4] += weight * (l * l * 0.5 + zeta2_half);
        }
    }
    for row in &mut result[1..] {
        row[1] = C::new(1., 0.);
    }
    let c0 = 1. - EULER;
    let c1 = c0 + EULER.powi(2) * 0.5 + zeta2_half;
    result[4][2] = C::new(c0, 0.);
    result[4][3] = C::new(c1, 0.);
    result[4][4] = C::new(
        c1 - EULER.powi(3) / 6. - EULER * zeta2_half - ZETA3 / 3.,
        0.,
    );
    result
}
