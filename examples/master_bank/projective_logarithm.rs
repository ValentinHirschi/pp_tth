//! Differentiate the analytically integrated massless parameter in epsilon.
use super::{C64, log_lower, norm};

fn principal_log(z: C64) -> C64 {
    C64::new(norm(z).ln(), z.im.atan2(z.re))
}

// The inversion and reflection identities place w=-log(1-z) inside
// |w| < 1.4, well within the 2π convergence disk of the Bernoulli series.
fn dilog(z: C64) -> C64 {
    let one = C64::new(1., 0.);
    let zeta_two = C64::new(std::f64::consts::PI.powi(2) / 6., 0.);
    if z == one {
        return zeta_two;
    }
    if norm(z) > 1. {
        let l = principal_log(-z);
        return -dilog(one / z) - zeta_two - l * l * 0.5;
    }
    if z.re > 0.5 {
        return zeta_two - principal_log(z) * principal_log(one - z) - dilog(one - z);
    }
    let w = -principal_log(one - z);
    // B_(2k)/(2k+1)! for k=1..11.
    const COEFF: [f64; 11] = [
        1. / 36.,
        -1. / 3600.,
        1. / 211680.,
        -1. / 10886400.,
        1. / 526901760.,
        -691. / (2730. * 6227020800.),
        7. / (6. * 1307674368000.),
        -3617. / (510. * 355687428096000.),
        43867. / (798. * 121645100408832000.),
        -174611. / (330. * 51090942171709440000.),
        854513. / (138. * 25852016738884976640000.),
    ];
    let w2 = w * w;
    let tail = COEFF
        .iter()
        .rev()
        .fold(C64::new(0., 0.), |a, &c| C64::new(c, 0.) + w2 * a);
    w - w2 * 0.25 + w * w2 * tail
}

/// After t=1/(1+z), the exact measure is
/// Γ(2+ε) t^(1−ε) [B+(A−B)t]^(−2−ε) dt. The finite integrand was
/// divided by the real squared-invariant scale S; the logarithm restores S.
pub(super) fn first_order(a: C64, b: C64, finite: C64, log_scale: f64) -> C64 {
    const EULER: f64 = 0.5772156649015329;
    let one = C64::new(1., 0.);
    let delta = a - b;
    let l_b = log_lower(b);
    let (log_t, log_c) = if norm(delta) < 0.125 * norm(b) {
        let z = delta / b;
        let mut t = C64::new(0., 0.);
        let mut c = C64::new(0., 0.);
        let mut harmonic = 0.;
        let mut power = one;
        for k in 0..22 {
            let n = k as f64;
            t -= power * ((n + 1.) / (n + 2.).powi(2));
            if k > 0 {
                harmonic += 1. / n;
            }
            c += power * ((n - (n + 1.) * harmonic) / (n + 2.));
            power *= -z;
        }
        (t / (b * b), l_b * finite + c / (b * b))
    } else {
        let l_a = log_lower(a);
        let dl = l_a - l_b;
        let d2 = delta * delta;
        (
            (dilog(one - a / b) + dl) / d2,
            (dl * (l_a + l_b) * 0.5 + (b / a) * (l_a + one) - (l_b + one)) / d2,
        )
    };
    finite * (1. - EULER - log_scale) - log_t - log_c
}

/// The logarithm of the eliminated line's normalized Feynman parameter is
/// log(z/U)=log(1-t). Its exact integral uses the same physical log branches.
pub(super) fn log_massless_fraction(a: C64, b: C64) -> C64 {
    let one = C64::new(1., 0.);
    let delta = a - b;
    if norm(delta) < 0.125 * norm(b) {
        let z = -delta / b;
        let mut power = one;
        let mut harmonic = 1.;
        let mut sum = C64::new(0., 0.);
        for k in 0..22 {
            let n = k as f64;
            harmonic += 1. / (n + 2.);
            sum -= power * ((n + 1.) * harmonic / (n + 2.));
            power *= z;
        }
        return sum / (b * b);
    }
    ((b / a) * (log_lower(a) - log_lower(b)) - dilog(one - b / a)) / (delta * delta)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn euclidean_parameter_and_dilog_control() {
        let one = C64::new(1., 0.);
        let x = C64::new(0.5, 0.);
        assert!(
            (dilog(x).re - (std::f64::consts::PI.powi(2) / 12. - f64::ln(2.).powi(2) / 2.)).abs()
                < 2e-15
        );
        assert!((dilog(-one).re + std::f64::consts::PI.powi(2) / 12.).abs() < 2e-15);
        for (a, b) in [(2., 1.), (1.03, 1.), (0.05, 2.)] {
            let (z, y) = (C64::new(a, 0.), C64::new(b, 0.));
            let exact = first_order(z, y, super::super::massless_parameter(z, y), 0.);
            let reference = super::super::gauss_legendre(160)
                .iter()
                .map(|&(u, w)| {
                    let t = u * u;
                    let c = b + (a - b) * t;
                    w * 2. * u * t / (c * c) * (1. - 0.5772156649015329 - t.ln() - c.ln())
                })
                .sum::<f64>();
            assert!(norm(exact - C64::new(reference, 0.)) < 1e-12 * reference.abs().max(1.));
        }
    }

    #[test]
    fn opposite_physical_sides_follow_the_eliminated_parameter() {
        let one = C64::new(1., 0.);
        for (a, b) in [
            (C64::new(-2., -0.22), C64::new(3., -0.5)),
            (C64::new(2., -0.35), C64::new(-5., -0.25)),
        ] {
            let exact = first_order(a, b, super::super::massless_parameter(a, b), 0.);
            let mut measured = C64::new(0., 0.);
            let mut fraction = C64::new(0., 0.);
            let grid = super::super::gauss_legendre(128);
            for panel in 0..8 {
                for &(node, weight) in &grid {
                    let u = (panel as f64 + node) / 8.;
                    let t = u * u;
                    let c = b + (a - b) * t;
                    measured += (one * (1. - 0.5772156649015329 - t.ln()) - log_lower(c)) / (c * c)
                        * (2. * u * weight * t / 8.);
                    let t = 1. - u * u;
                    let c = b + (a - b) * t;
                    fraction += one / (c * c) * (4. * u * weight * t * u.ln() / 8.);
                }
            }
            assert!(
                norm(exact - measured) < 4e-13,
                "A={a}, B={b}, closed form {exact}, quadrature {measured}, difference {}",
                norm(exact - measured)
            );
            assert!(norm(log_massless_fraction(a, b) - fraction) < 4e-11);
        }
    }
}
