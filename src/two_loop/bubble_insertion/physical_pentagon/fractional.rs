//! Physical unit-numerator scalar at continuous negative ε. The closed
//! massless loop is analytically continued and the outer loop is infrared
//! convergent. Two Schwinger parameters integrate to a Gauss function.
use super::super::gamma;
use super::{IntegrationOrder, PhysicalScalar, TailSlice, physical_grid, scalar_at_minus_third};
use crate::amplitude::C64;

// Used at |z| ≤ 2/3, after analytic continuation of the original argument.
fn series(a: f64, b: f64, c: f64, z: f64) -> f64 {
    let mut sum = 1.;
    let mut term = 1.;
    for n in 0..240 {
        let k = n as f64;
        term *= (a + k) * (b + k) * z / ((c + k) * (k + 1.));
        sum += term;
        if term.abs() < 3e-16 * sum.abs().max(1.) {
            break;
        }
    }
    sum
}

struct LowerPower {
    power: f64,
    negative: C64,
}
impl LowerPower {
    fn new(p: f64) -> Self {
        let ang = -std::f64::consts::PI * p;
        Self {
            power: p,
            negative: C64::new(ang.cos(), ang.sin()),
        }
    }
    fn eval(&self, x: f64) -> C64 {
        let a = x.abs().powf(self.power);
        if x < 0. {
            self.negative * a
        } else {
            C64::new(a, 0.)
        }
    }
}

struct Continuation {
    eps: f64,
    a: f64,
    b: f64,
    c: f64,
    small_regular: f64,
    small_singular: f64,
    large_a: f64,
    large_b: f64,
    neg_a: LowerPower,
    neg_b: LowerPower,
    b_minus_a: LowerPower,
    small_power: LowerPower,
}

impl Continuation {
    fn new(e: f64) -> Self {
        let (a, b, c) = (2. + 2. * e, -e, 1. - e);
        Self {
            eps: e,
            a,
            b,
            c,
            small_regular: gamma(c) * gamma(-1. - 2. * e) / gamma(-1. - 3. * e),
            small_singular: -e / (1. + 2. * e),
            large_a: gamma(c) * gamma(b - a) / (gamma(b) * gamma(c - a)),
            large_b: gamma(c) * gamma(a - b) / gamma(a),
            neg_a: LowerPower::new(-a),
            neg_b: LowerPower::new(-b),
            b_minus_a: LowerPower::new(b - a),
            small_power: LowerPower::new(-1. - 2. * e),
        }
    }

    // y^(−a) ₂F₁(a,b;1+b;1−x/y), with both x and y carrying −i0.
    fn weight(&self, x: f64, y: f64) -> C64 {
        let ratio = x / y;
        let z = 1. - ratio;
        if ratio.abs() <= 0.5 {
            let regular = self.neg_a.eval(y) * (self.small_regular * (1. - ratio).powf(self.eps));
            let singular = self.small_power.eval(x)
                * (self.small_singular * series(-1. - 3. * self.eps, 1., -2. * self.eps, ratio)
                    / y);
            return regular + singular;
        }
        if z.abs() <= 0.6 {
            return self.neg_a.eval(y) * series(self.a, self.b, self.c, z);
        }
        if (-2. ..0.).contains(&z) {
            return self.neg_a.eval(y)
                * (ratio.powf(-self.b) * series(self.c - self.a, self.b, self.c, z / (z - 1.)));
        }
        let leading = self.neg_a.eval(x - y)
            * (self.large_a * series(self.a, self.a - self.b, 1. + self.a - self.b, 1. / z));
        let second = self.b_minus_a.eval(y) * self.neg_b.eval(x - y) * self.large_b;
        leading + second
    }
}

/// Ordinary seven-denominator scalar with ε in [−1/3,0). The endpoint
/// exponent coalesces at −1/3, for which an exact independent formula is used.
/// The map power resolves overlapping soft endpoints. Convergence must be
/// checked by changing both quadrature order and map power before a fit.
pub fn ordinary_scalar(
    chart: [f64; 7],
    epsilon: f64,
    order: usize,
    power: i32,
    slot: IntegrationOrder,
) -> Result<PhysicalScalar, String> {
    if epsilon == -1. / 3. {
        return scalar_at_minus_third(chart, order, slot, false);
    }
    if !(-1. / 3. < epsilon && epsilon < 0.) || !(2..=24).contains(&power) {
        return Err("expected −1/3 ≤ ε < 0 and an endpoint-map power from 2 to 24".into());
    }
    let (nodes, slices) = physical_grid(chart, order, slot, power)?;
    let s = chart[3];
    let e = epsilon;
    let f = Continuation::new(e);
    let bubble = gamma(e) * gamma(1. - e).powi(2) / gamma(2. - 2. * e);
    let norm = -bubble * gamma(3. + 2. * e) / (gamma(1. + e) * (2. + 2. * e) * (-e));
    let mut total = C64::new(0., 0.);
    let mut comp = C64::new(0., 0.);
    let mut evaluations = 0;
    for TailSlice { m, a, b, c, weight } in slices {
        let cut = m / b;
        // The abscissas where the monomials of F or U exchange dominance
        // resolve the soft corners that a single interval on b would miss.
        let mut knots = [
            0.,
            1.,
            a / s,
            c / s,
            cut.abs(),
            m.abs() / c,
            (m.abs() / s).sqrt(),
            f64::INFINITY,
        ];
        knots.sort_by(f64::total_cmp);
        for side in knots.windows(2) {
            let (lo, hi) = (side[0], side[1]);
            if hi == lo {
                continue;
            }
            let logspan = if lo > 0. && hi.is_finite() {
                (hi / lo).ln()
            } else {
                0.
            };
            for &(z, cz, w) in &nodes {
                let (v, x, j) = if lo == 0. {
                    let v = hi * z;
                    (v, if hi == cut { m * cz } else { m - b * v }, hi)
                } else if hi.is_infinite() {
                    let inc = lo * z / cz;
                    (
                        lo + inc,
                        if lo == cut {
                            -b * inc
                        } else {
                            m - b * (lo + inc)
                        },
                        lo / (cz * cz),
                    )
                } else {
                    let v = lo * (logspan * z).exp();
                    let x = if lo == cut {
                        -b * lo * (logspan * z).exp_m1()
                    } else if hi == cut {
                        -b * hi * (-logspan * cz).exp_m1()
                    } else {
                        m - b * v
                    };
                    (v, x, v * logspan)
                };
                let h = a + s * v;
                let k = 1. + v;
                let d = f.weight(x / k, -h) - f.weight(x / k, c);
                let term = d * (v.powf(e) * k.powf(e) / (h + c) * weight * w * j);
                let y = term - comp;
                let next = total + y;
                comp = (next - total) - y;
                total = next;
                evaluations += 1;
            }
        }
    }
    let value = total * norm;
    if !value.re.is_finite() || !value.im.is_finite() {
        return Err("nonfinite general-ε pentagon integral at this grid resolution".into());
    }
    Ok(PhysicalScalar { value, evaluations })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn separate_lower_edge_phases_agree_with_high_precision_gauss_function() {
        // 70-decimal complex ₂F₁ with each original argument shifted by −i10⁻⁶⁵.
        let f = Continuation::new(-0.15);
        let controls = [
            (0.03, 1.42, 2.304141270915564, 0.),
            (-0.12, 1.4, 0.16371579621801945, 0.6296783689130049),
            (1.9, -0.4, 0.492904958099008, -3.29241564618262),
            (-1.9, 0.4, 2.953342475460150, 1.536464873529368),
            (4.2, 0.8, 1.0638895423274935, 0.),
            (-1.2, -0.7, 0.9626589498592319, -1.324986374166013),
            (-0.85, -0.7, 1.033343917066494, -1.422275885079187),
        ];
        for (x, y, re, im) in controls {
            let v = f.weight(x, y);
            assert!((v.re - re).hypot(v.im - im) < 1e-13, "{x} {y} {v:?}");
        }
    }
}
