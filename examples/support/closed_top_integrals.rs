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

// Integrate the second Feynman parameter of C0(0,0,s) first. With
// F=1−s x(1−x)−i0 this gives −Γ(1+ε)/(sε) ∫dx [F^{−ε}−1]/x.
// The same one-dimensional contour independently integrates B0(s).
pub fn on_shell_gluon_spectra(s: f64, n: usize) -> [[C; 3]; 5] {
    let z2 = std::f64::consts::PI.powi(2) / 12.;
    let z3 = 1.202_056_903_159_594_2;
    let mut m = [[C::default(); 3]; 5];
    for (t, w) in gauss_rule(n) {
        let (x, dx, _, l) = deform(t, -s, s, s);
        let log = C::new(-EULER, 0.) - l;
        let b = dx * w;
        let c = b / (x * s);
        m[2][1] += b * l;
        m[3][1] += b * (l * l * 0.5 + z2);
        m[4][1] += b * (l * l * l / 6. + l * z2 - z3 / 3.);
        m[2][2] += c * log;
        m[3][2] += c * (-log * EULER - log * log / 2.);
        m[4][2] +=
            c * (log * (EULER * EULER / 2. + z2) + log * log * (EULER / 2.) + log * log * log / 6.);
    }
    let f = 1. - EULER;
    let g = f + EULER * EULER / 2. + z2;
    for (n, v) in [0., 1., f, g, g - EULER.powi(3) / 6. - EULER * z2 - z3 / 3.]
        .into_iter()
        .enumerate()
    {
        m[n][0] = C::new(v, 0.);
    }
    m[1][1] = C::new(1., 0.);
    m
}

pub fn adaptive_closed_top_spectra(
    point: &ClosedTopPoint,
    inv: [f64; 3],
) -> Result<pp_tth::amplitude::ClosedTopScalars, String> {
    let mut prior = closed_top_parameter_spectra(point, 96);
    let order = [4, 1, 2, 3, 0]; // parameter integral uses C0,Bs,Bu,Bh,A0
    for n in [192, 384, 768, 1536] {
        let fine = closed_top_parameter_spectra(point, n);
        let mut solved = true;
        let mut coefficients = Vec::new();
        let mut absolute_errors = Vec::new();
        for power in 0..5 {
            let row = order.map(|i| fine[i][power]);
            let errors = order.map(|i| (fine[i][power] - prior[i][power]).norm_squared().sqrt());
            solved &= row
                .iter()
                .zip(&errors)
                .all(|(v, e)| *e < 3e-12 * (1.0 + v.norm_squared().sqrt()));
            coefficients.push(row);
            absolute_errors.push(errors);
        }
        if solved {
            return Ok(pp_tth::amplitude::ClosedTopScalars {
                invariants: inv,
                coefficients,
                absolute_errors,
            });
        }
        prior = fine;
    }
    Err("timelike parameter integral failed the nested quadrature check".into())
}

pub(super) fn massive_gg(
    s: f64,
) -> Result<pp_tth::two_loop::double_polarization::MassiveGluonSpectrum, String> {
    let mut old = on_shell_gluon_spectra(s, 96);
    for n in [192, 384, 768, 1536] {
        let new = on_shell_gluon_spectra(s, n);
        let converged = new
            .iter()
            .flatten()
            .zip(old.iter().flatten())
            .all(|(v, w)| (*v - *w).norm_squared().sqrt() < 3e-12 * (1. + v.norm_squared().sqrt()));
        if converged {
            return Ok(
                pp_tth::two_loop::double_polarization::MassiveGluonSpectrum {
                    s_over_mt_squared: s,
                    coefficients: std::array::from_fn(|n| new[n + 1]),
                    absolute_errors: std::array::from_fn(|n| {
                        std::array::from_fn(|j| {
                            (new[n + 1][j] - old[n + 1][j]).norm_squared().sqrt()
                        })
                    }),
                },
            );
        }
        old = new;
    }
    Err("on-shell gluon triangle quadrature failed convergence".into())
}
