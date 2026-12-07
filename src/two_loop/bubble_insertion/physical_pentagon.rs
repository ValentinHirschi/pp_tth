//! A finite unpinched scalar for the two physical qqbar bubble pentagons.
//! With μq²=−q_perp² the UV bubble gives Γ(ε), while the HV numerator
//! shifts the remaining loop to 6−2ε dimensions with prefactor −ε.
//! Their product gives exactly minus the finite six-dimensional pentagon.
use crate::amplitude::C64;
use serde::Serialize;

pub mod fractional;

/// Interior Gauss-Legendre nodes and weights on [0,1].
pub fn gauss_legendre(order: usize) -> Vec<(f64, f64)> {
    (0..order)
        .map(|i| {
            let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (order as f64 + 0.5)).cos();
            let mut derivative = 1.;
            for _ in 0..32 {
                let (mut a, mut b) = (1., x);
                for k in 2..=order {
                    let c = ((2 * k - 1) as f64 * x * b - (k - 1) as f64 * a) / k as f64;
                    a = b;
                    b = c;
                }
                derivative = order as f64 * (a - x * b) / (1. - x * x);
                let change = b / derivative;
                x -= change;
                if change.abs() < 2e-16 {
                    break;
                }
            }
            (
                (1. + x) * 0.5,
                1. / ((1. - x * x) * derivative * derivative),
            )
        })
        .collect()
}

/// Choose which of the two non-adjacent massless-line parameters remains
/// numerical. Integrating the crossed ordering is an independent grid check.
#[derive(Clone, Copy, Debug, Serialize)]
pub enum IntegrationOrder {
    FirstMassless,
    FourthMassless,
}

/// Signed scalar in the raw measure, stripped of T_F n_l and the Dirac trace.
#[derive(Clone, Debug, Serialize)]
pub struct PhysicalScalar {
    pub value: C64,
    pub evaluations: u64,
}

/// Two leading Laurent coefficients of the unpinched scalar with unit
/// numerator. The three soft triangles exhaust its double outer poles.
/// Subtracting them leaves one collinear residue on each massless beam.
#[derive(Clone, Debug, Serialize)]
pub struct OrdinaryPoles {
    pub epsilon_minus3: C64,
    pub epsilon_minus2: C64,
}

pub fn ordinary_poles(
    chart: [f64; 7],
    dressed_slot: IntegrationOrder,
) -> Result<OrdinaryPoles, String> {
    let [v12, v23, v34, s, v15, mt2, mh2] = chart;
    let (mut st, mut u, mut delta_a, mut delta_b) = (-v15, -v34, v12 + mh2, v23 + mh2);
    if !chart.iter().all(|x| x.is_finite())
        || [st, u, delta_a, delta_b, s, mt2, mh2]
            .iter()
            .any(|&x| x <= 0.)
    {
        return Err("expected finite physical ttH invariants".into());
    }
    if matches!(dressed_slot, IntegrationOrder::FirstMassless) {
        std::mem::swap(&mut st, &mut u);
        std::mem::swap(&mut delta_a, &mut delta_b);
    }
    let gamma = rug::Float::with_val(100, rug::float::Constant::Euler).to_f64();
    let pi = std::f64::consts::PI;
    let lead = (-1. / (8. * u * delta_b) + 1. / (2. * st * u) - 1. / (2. * st * delta_a)) / s;
    let soft_a = (4. * u.ln() - 2. * mt2.ln() + gamma) / (8. * s * u * delta_b);
    let soft_b = C64::new(-gamma - 2. * s.ln(), 2. * pi) * (1. / (2. * s * st * u));
    let soft_c =
        C64::new(2. * st.ln() - mt2.ln() + gamma + s.ln(), -pi) * (1. / (2. * s * st * delta_a));
    let collinear = |delta: f64, r: f64, v: f64, n: f64| {
        C64::new((delta / r).ln(), -pi) * ((delta + r) / (n * s * v * delta * r))
    };
    let sub = C64::new(soft_a + (2. - gamma) * lead, 0.)
        + soft_b
        + soft_c
        + collinear(delta_b, st, u, 2.)
        + collinear(delta_a, u, st, 1.);
    Ok(OrdinaryPoles {
        epsilon_minus3: C64::new(lead, 0.),
        epsilon_minus2: sub,
    })
}

// Continuous divided difference of the lower-edge logarithm. When x and y
// straddle zero it is essential to continue the two logarithms separately.
fn log_difference(x: f64, y: f64) -> C64 {
    let diff = x - y;
    if diff == 0. {
        return C64::new(1. / x, 0.);
    }
    let rel = diff / y;
    if rel.abs() < 0.1 {
        return C64::new(rel.ln_1p() / diff, 0.);
    }
    let im = std::f64::consts::PI * (i32::from(y < 0.) - i32::from(x < 0.)) as f64;
    C64::new((x.abs().ln() - y.abs().ln()) / diff, im / diff)
}

/// Evaluate ∫dᴰl dᴰq μq² / [l²(l−q)² q² ∏ᵢPᵢ] at ε⁰, in the raw
/// dᴰk/(iπ^(D/2)) convention. D108 puts the doubled gluon on published
/// T0 slot 4, and D109 puts it on slot 1. At ε⁰ these insertions coincide.
/// Input order is (v12,v23,v34,v45,v15,mt²,mH²) with μref²=1.
pub fn finite_hv_moment(
    chart: [f64; 7],
    order: usize,
    placement: IntegrationOrder,
) -> Result<PhysicalScalar, String> {
    integrate(chart, order, placement, Kernel::Hv)
}

/// For D=14/3, the ordinary scalar with *unit* original powers has
/// projective U exponent zero after bubble subintegration. The remaining
/// doubled gluon is on the indicated T0 slot, now with effective power 2/3.
/// Each evaluation integrates two additional parameters exactly. Selecting
/// the beta integral changes which parameter remains in the numerical grid.
pub fn scalar_at_minus_third(
    chart: [f64; 7],
    order: usize,
    dressed_slot: IntegrationOrder,
    use_beta_integral: bool,
) -> Result<PhysicalScalar, String> {
    let eps = -1. / 3.;
    let g = super::gamma(eps) * super::gamma(1. - eps).powi(2) / super::gamma(2. - 2. * eps);
    let (placement, kernel, factor) = if use_beta_integral {
        let placement = match dressed_slot {
            IntegrationOrder::FirstMassless => IntegrationOrder::FourthMassless,
            IntegrationOrder::FourthMassless => IntegrationOrder::FirstMassless,
        };
        let c = -g * super::gamma(7. / 3.) / super::gamma(2. / 3.)
            * 0.75
            * super::gamma(2. / 3.).powi(2)
            / super::gamma(4. / 3.);
        (
            placement,
            Kernel::Beta,
            C64::new(-0.5 * c, 0.5 * 3f64.sqrt() * c),
        )
    } else {
        (
            dressed_slot,
            Kernel::Fractional,
            C64::new(g * super::gamma(1. / 3.) / super::gamma(2. / 3.), 0.),
        )
    };
    let mut result = integrate(chart, order, placement, kernel)?;
    result.value = result.value * factor;
    Ok(result)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kernel {
    Hv,
    Fractional,
    Beta,
}

#[derive(Copy, Clone)]
struct TailSlice {
    m: f64,
    a: f64,
    b: f64,
    c: f64,
    weight: f64,
}

type Rule = Vec<(f64, f64, f64)>;
fn physical_grid(
    chart: [f64; 7],
    order: usize,
    placement: IntegrationOrder,
    power: i32,
) -> Result<(Rule, Vec<TailSlice>), String> {
    let [v12, v23, v34, s, v15, mt2, mh2] = chart;
    if !(4..=256).contains(&order)
        || !chart.iter().all(|v| v.is_finite())
        || [v12 + mh2, v23 + mh2, -v34, s, -v15, mt2, mh2]
            .iter()
            .any(|v| *v <= 0.)
    {
        return Err("expected physical ttH invariants and a quadrature order from 4 to 256".into());
    }
    let nodes = gauss_legendre(order)
        .into_iter()
        .map(|(t, w)| {
            let a = t.powi(power);
            let b = (1. - t).powi(power);
            let (u, cu) = (a / (a + b), b / (a + b));
            (u, cu, f64::from(power) * w * u * cu / (t * (1. - t)))
        })
        .collect::<Vec<_>>();
    let mut intervals = vec![0., 1.];
    if mh2 >= 4. * mt2 {
        let root = (1. - 4. * mt2 / mh2).sqrt();
        let tminus = 2. * mt2 / (mh2 * (1. + root));
        intervals.insert(1, tminus);
        if root > 0. {
            intervals.insert(2, 1. - tminus);
        }
    }
    let mut slices = vec![];
    for segment in intervals.windows(2) {
        let (left, right) = (segment[0], segment[1]);
        for &(u, cu, wt) in &nodes {
            let t = left * cu + right * u;
            let ct = (1. - left) * cu + (1. - right) * u;
            let m = if intervals.len() > 2 {
                let root = intervals[1];
                mh2 * ((left - root) * cu + (right - root) * u)
                    * ((left - (1. - root)) * cu + (right - (1. - root)) * u)
            } else {
                mt2 - mh2 * t * ct
            };
            let mut a = (mh2 + v12) * ct;
            let mut b = (mh2 + v23) * t;
            if matches!(placement, IntegrationOrder::FirstMassless) {
                std::mem::swap(&mut a, &mut b);
            }
            let c = -v15 * t - v34 * ct;
            slices.push(TailSlice {
                m,
                a,
                b,
                c,
                weight: (right - left) * wt,
            });
        }
    }
    Ok((nodes, slices))
}

fn integrate(
    chart: [f64; 7],
    order: usize,
    placement: IntegrationOrder,
    kernel: Kernel,
) -> Result<PhysicalScalar, String> {
    let s = chart[3];
    let power = if kernel == Kernel::Hv { 3 } else { 6 };
    let (nodes, slices) = physical_grid(chart, order, placement, power)?;
    let mut value = C64::new(0., 0.);
    let mut correction = C64::new(0., 0.);
    let mut evaluations = 0;
    for TailSlice { m, a, b, c, weight } in slices {
        let scale = if kernel == Kernel::Hv {
            1.
        } else {
            (m.abs() / b).max(a / s)
        };
        for tail in [false, true] {
            if !tail && m <= 0. {
                continue;
            }
            for &(z, cz, wz) in &nodes {
                // x=m−b v evaluated without subtracting nearly equal
                // quantities when the node approaches the physical cut.
                let (v, x, j) = if !tail {
                    (m * z / b, m * cz, m / b)
                } else if m > 0. {
                    (
                        m / b + scale * z / cz,
                        -b * scale * z / cz,
                        scale / (cz * cz),
                    )
                } else {
                    (scale * z / cz, m - b * scale * z / cz, scale / (cz * cz))
                };
                let h = a + s * v;
                let k = 1. + v;
                let density = match kernel {
                    Kernel::Hv => {
                        (log_difference(x, -h * k) - log_difference(x, c * k)) * (1. / (h + c))
                    }
                    Kernel::Fractional | Kernel::Beta => {
                        let beta = kernel == Kernel::Beta;
                        let power = if beta { 2. / 3. } else { 1. / 3. };
                        let factor = if beta {
                            h.powf(-2. / 3.)
                        } else {
                            v.powf(-1. / 3.) / h
                        };
                        let magnitude = x.abs().powf(-power) * factor / c;
                        if x < 0. {
                            C64::new(if beta { -0.5 } else { 0.5 }, 0.5 * 3f64.sqrt()) * magnitude
                        } else {
                            C64::new(magnitude, 0.)
                        }
                    }
                };
                let term = density * (weight * wz * j);
                let y = term - correction;
                let next = value + y;
                correction = (next - value) - y;
                value = next;
                evaluations += 1;
            }
        }
    }
    if !value.re.is_finite() || !value.im.is_finite() {
        return Err("nonfinite penta-bubble physical integral".into());
    }
    Ok(PhysicalScalar { value, evaluations })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn both_physical_sides_of_the_logarithm_and_fractional_power_survive() {
        let s2 = [
            124. / 3.,
            34. / 3.,
            -100. / 13.,
            518. / 5.,
            -36. / 5.,
            176. / 255.,
            37. / 9.,
        ];
        let hv = finite_hv_moment(s2, 64, IntegrationOrder::FourthMassless)
            .unwrap()
            .value;
        assert!(
            (hv.re + 0.0048029048579596).abs() < 1e-12
                && (hv.im + 0.0047696741652206).abs() < 1e-12
        );
        let ordinary = scalar_at_minus_third(s2, 72, IntegrationOrder::FirstMassless, true)
            .unwrap()
            .value;
        assert!(
            (ordinary.re + 0.0309047081721).abs() < 1e-11
                && (ordinary.im + 0.0290435815407).abs() < 1e-11
        );
    }
}
