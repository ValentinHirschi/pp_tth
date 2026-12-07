//! Closed-top contribution to q q̄ → t t̄ H. The polarization and the two
//! orientations of the top triangle form the complete single-heavy-flavour
//! bare sector. All five scalar masters are evaluated at the same point.
use std::{array, f64::consts::PI};

use super::{C64, QqBorn};
use crate::{
    families::Channel,
    renormalization::{TopCoupling, closed_top_counterterm},
    transport::{ClosedTopMaster, ClosedTopMasters, ClosedTopPoint, ClosedTopTransport},
};
use serde::Serialize;
use symbolica::prelude::{Float, RealLike};
use symbolica_amflow::ComplexFloat;

// Master order A0, B0(s), B0(u), B0(h), C0(s,u,h); internal mass set to one.
type Weights = [f64; 5];
// Affine polynomials in three inverse propagators, with constant term first.
type Affine = [f64; 4];
const PINCH: [usize; 3] = [2, 3, 1]; // cancelling D0,D1,D2 leaves Bu,Bh,Bs

/// Raw d^Dl/(iπ^{D/2}) coefficients. Rows ascend in ε from −2 through
/// last_power; columns are the five ordered masters above. Values may come
/// directly from RustFlow or from its physical DE transport.
pub struct ClosedTopScalars {
    pub invariants: [f64; 3],
    pub coefficients: Vec<[C64; 5]>,
    pub absolute_errors: Vec<[f64; 5]>,
}

impl ClosedTopScalars {
    pub fn from_direct(m: &ClosedTopMasters, last_power: i32) -> Result<Self, String> {
        let masters = [
            &m.tadpole,
            &m.bubble_s,
            &m.bubble_u,
            &m.bubble_h,
            &m.triangle,
        ];
        Self::collect(&m.point, last_power, |i, n| {
            masters[i]
                .coefficients
                .get(&n)
                .zip(masters[i].comparison_errors.get(&n))
        })
    }

    pub fn from_transport(m: &ClosedTopTransport, last_power: i32) -> Result<Self, String> {
        use ClosedTopMaster::*;
        let order = [Tadpole, BubbleS, BubbleU, BubbleH, Triangle];
        Self::collect(&m.point, last_power, |i, n| {
            m.coefficient(order[i], n).zip(m.error(order[i], n))
        })
    }

    fn collect<'a>(
        point: &ClosedTopPoint,
        last_power: i32,
        get: impl Fn(usize, i32) -> Option<(&'a ComplexFloat, &'a Float)>,
    ) -> Result<Self, String> {
        if !(-2..=2).contains(&last_power) {
            return Err("closed-top Laurent powers supported through ε²".into());
        }
        let mut coefficients = Vec::new();
        let mut absolute_errors = Vec::new();
        for order in -2..=last_power {
            let mut row = [C64::default(); 5];
            let mut errors = [0.; 5];
            for i in 0..5 {
                let (c, e) = get(i, order)
                    .ok_or_else(|| format!("missing master coefficient or error {i}, ε^{order}"))?;
                row[i] = C64::new(c.re.to_f64(), c.im.to_f64());
                errors[i] = e.to_f64();
            }
            coefficients.push(row);
            absolute_errors.push(errors);
        }
        Ok(Self {
            invariants: [point.s.to_f64(), point.u.to_f64(), point.h.to_f64()],
            coefficients,
            absolute_errors,
        })
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct HeavyVirtualHelicity {
    pub helicities: [i8; 4],
    pub bare_amplitude: Vec<C64>,
    pub renormalized_amplitude: Vec<C64>,
    pub bare_interference: Vec<C64>,
    pub renormalized_interference: Vec<C64>,
    /// Propagated absolute scalar-integral uncertainty before binary64 rounding.
    pub master_amplitude_abs_error: Vec<f64>,
}

#[derive(Clone, Debug, Serialize)]
pub struct QqHeavyQuarkLoop {
    pub epsilon_powers: Vec<i32>,
    /// At each ε order the entries multiply Born, the triangle metric
    /// current, and the triangle momentum current. Includes one T_F/(16π²).
    pub bare_weights: Vec<[C64; 3]>,
    pub counterterm: Vec<f64>,
    pub bare_interference: Vec<C64>,
    pub renormalized_interference: Vec<C64>,
    pub helicities: [HeavyVirtualHelicity; 16],
}

fn affine_integral(a: Affine) -> Weights {
    let mut w = [0.; 5];
    w[4] = a[0];
    for i in 0..3 {
        w[PINCH[i]] = a[i + 1];
    }
    w
}

// D_i/(D_j D_k) reduces to A0 + [(Q_i−Q_j)²+(Q_i−Q_k)²−(Q_j−Q_k)²] B_jk/2.
// It follows by shifting the equal-mass two-point tensor of rank one.
fn product_integral(a: Affine, b: Affine, repeated: [f64; 3]) -> Weights {
    let mut out = affine_integral(array::from_fn(|i| {
        if i == 0 {
            a[0] * b[0]
        } else {
            a[0] * b[i] + b[0] * a[i]
        }
    }));
    for i in 0..3 {
        for j in 0..3 {
            let value = a[i + 1] * b[j + 1];
            out[0] += value;
            if i == j {
                out[PINCH[i]] += value * repeated[i];
            }
        }
    }
    out
}

/// Rational reduction of the two conserved triangle currents and the
/// transverse massive vacuum polarization, expanded at D=4−2ε.
#[derive(Clone, Debug)]
pub struct QqHeavyQuarkProjection {
    invariants: [f64; 3],
    // [Taylor power][Born/metric/crossed current][scalar integral]
    coefficients: [[Weights; 3]; 5],
}

impl QqHeavyQuarkProjection {
    /// Taylor order, conserved current, then A0, Bs, Bu, Bh, Csuh.
    pub(crate) fn dimensional_coefficients(&self) -> &[[[f64; 5]; 3]; 5] {
        &self.coefficients
    }
    pub fn prepare(invariants: [f64; 3]) -> Result<Self, String> {
        if !invariants.iter().all(|q| q.is_finite() && *q > 0.) {
            return Err("nonpositive or nonfinite closed-top invariant".into());
        }
        let triangle = Self::triangle_coefficients(invariants)?;
        let polarization = super::massive_vacuum_coefficients(invariants[0])?;
        let coefficients = array::from_fn(|n| {
            let mut vacuum = [0.; 5];
            vacuum[..2].copy_from_slice(&polarization[n]);
            [vacuum, triangle[n][0], triangle[n][1]]
        });
        Ok(Self {
            invariants,
            coefficients,
        })
    }

    /// Off-shell Hgg triangle with equal internal mass one. Its two
    /// currents multiply J·L and (J·r)(L·p), where p²=s, r²=u and
    /// (p+r)²=h. The same tensor applies to an incoming on-shell gluon.
    pub(crate) fn triangle_coefficients([s, u, h]: [f64; 3]) -> Result<[[Weights; 2]; 5], String> {
        let v = (h - s - u) / 2.;
        let gram = s.mul_add(u, -v * v);
        if gram >= 0. || !gram.is_finite() {
            return Err("closed-top triangle requires a nondegenerate physical recoil".into());
        }
        // p=q_in, r=−q_tt, denominators l²−1,(l+p)²−1,(l+p+r)²−1.
        let lp = [-s / 2., -0.5, 0.5, 0.];
        let lr = [(s - h) / 2., 0., -0.5, 0.5];
        let alpha: Affine = array::from_fn(|i| (u * lp[i] - v * lr[i]) / gram);
        let beta: Affine = array::from_fn(|i| (s * lr[i] - v * lp[i]) / gram);
        let repeated = [(s + h - u) / 2., (s + u - h) / 2., (h + u - s) / 2.];
        let l2 = affine_integral([1., 1., 0., 0.]);
        let along_p = product_integral(alpha, lp, repeated);
        let along_r = product_integral(beta, lr, repeated);
        let perpendicular: Weights = array::from_fn(|i| l2[i] - along_p[i] - along_r[i]);
        let metric = affine_integral([-v, 0., -1., 0.]);
        let alpha_beta = product_integral(alpha, beta, repeated);
        let linear = affine_integral(array::from_fn(|i| 4. * beta[i] + f64::from(i == 0)));
        // The contracted orientation is 4m{ U[-D1−p·r+4 l_perp²/(D−2)]
        // + V[4αβ+4β+1+4(p·r)l_perp²/((D−2)G)] }, where
        // U=J·L, V=(J·r)(L·p), l_parallel=αp+βr. There are two equal
        // traced colour orientations, and the closed fermion loop carries −1.
        Ok(array::from_fn(|n| {
            let leading = f64::from(n == 0);
            let metric_weight =
                array::from_fn(|i| -8. * (leading * metric[i] + 2. * perpendicular[i]));
            let momentum_weight = array::from_fn(|i| {
                -8. * (leading * (4. * alpha_beta[i] + linear[i])
                    + 2. * v * perpendicular[i] / gram)
            });
            [metric_weight, momentum_weight]
        }))
    }

    pub(crate) fn validate_inputs(
        &self,
        born: &QqBorn,
        masters: &ClosedTopScalars,
    ) -> Result<usize, String> {
        for other in [masters.invariants, born.closed_top_invariants] {
            for (a, b) in self.invariants.into_iter().zip(other) {
                if !b.is_finite() || (a - b).abs() > 128. * f64::EPSILON * a.abs().max(1.) {
                    return Err("heavy numerator, Born, and masters require identical s,u,h".into());
                }
            }
        }
        let count = masters.coefficients.len();
        if !(1..=5).contains(&count) || masters.absolute_errors.len() != count {
            return Err("closed-top masters require complete Laurent rows starting at ε^-2".into());
        }
        if !masters
            .coefficients
            .iter()
            .flatten()
            .all(|c| c.re.is_finite() && c.im.is_finite())
            || !masters
                .absolute_errors
                .iter()
                .flatten()
                .all(|e| e.is_finite() && *e >= 0.)
        {
            return Err("invalid closed-top integral or error".into());
        }
        Ok(count)
    }

    /// Per closed top flavour, g_s=|Htt|=1. The decoupled convention
    /// subtracts the top contribution to αs at zero external momentum.
    pub fn evaluate(
        &self,
        born: &QqBorn,
        masters: &ClosedTopScalars,
        mu_squared: f64,
        coupling: TopCoupling,
    ) -> Result<QqHeavyQuarkLoop, String> {
        let count = self.validate_inputs(born, masters)?;
        let ct = closed_top_counterterm(Channel::Qqbar, born.top_mass, mu_squared, coupling)?;
        let counterterm = ct[..count].to_vec();
        let log = 0.577_215_664_901_532_9 + mu_squared.ln() - 2. * born.top_mass.ln();
        let mut scale = [0.; 5];
        scale[0] = 0.5 / (16. * PI * PI);
        for n in 1..count {
            scale[n] = scale[n - 1] * log / (n as f64);
        }
        let weighted: [[Weights; 3]; 5] = array::from_fn(|n| {
            array::from_fn(|k| {
                array::from_fn(|j| {
                    (0..=n)
                        .map(|m| scale[m] * self.coefficients[n - m][k][j])
                        .sum::<f64>()
                })
            })
        });
        let mut bare_weights = Vec::with_capacity(count);
        for n in 0..count {
            let mut weight = [C64::default(); 3];
            for k in 0..3 {
                for m in 0..=n {
                    for j in 0..5 {
                        weight[k] += masters.coefficients[n - m][j] * weighted[m][k][j];
                    }
                }
            }
            bare_weights.push(weight);
        }
        let helicities = array::from_fn(|i| {
            let b = &born.helicities[i];
            let currents = [
                b.amplitude,
                b.heavy_triangle_currents[0],
                b.heavy_triangle_currents[1],
            ];
            let bare_amplitude: Vec<_> = bare_weights
                .iter()
                .map(|w| currents[0] * w[0] + currents[1] * w[1] + currents[2] * w[2])
                .collect();
            let renormalized_amplitude: Vec<_> = bare_amplitude
                .iter()
                .zip(&counterterm)
                .map(|(v, c)| *v + b.amplitude * c)
                .collect();
            let interference = |v: &C64| b.amplitude.conj() * v * 4.; // 2Re convention, SU(3) octet norm 2.
            let bare_interference = bare_amplitude.iter().map(interference).collect();
            let renormalized_interference =
                renormalized_amplitude.iter().map(interference).collect();
            let master_amplitude_abs_error = (0..count)
                .map(|n| {
                    let mut error = 0.;
                    for m in 0..=n {
                        for j in 0..5 {
                            let w = (0..3).fold(C64::default(), |sum, k| {
                                sum + currents[k] * weighted[m][k][j]
                            });
                            error += w.norm_squared().sqrt() * masters.absolute_errors[n - m][j];
                        }
                    }
                    error
                })
                .collect();
            HeavyVirtualHelicity {
                helicities: b.helicities,
                bare_amplitude,
                renormalized_amplitude,
                bare_interference,
                renormalized_interference,
                master_amplitude_abs_error,
            }
        });
        let bare_interference = (0..count)
            .map(|n| {
                helicities
                    .iter()
                    .fold(C64::default(), |v, h| v + h.bare_interference[n])
            })
            .collect::<Vec<_>>();
        let renormalized_interference = (0..count)
            .map(|n| {
                helicities
                    .iter()
                    .fold(C64::default(), |v, h| v + h.renormalized_interference[n])
            })
            .collect::<Vec<_>>();
        if !bare_interference
            .iter()
            .chain(&renormalized_interference)
            .all(|c| c.re.is_finite() && c.im.is_finite())
        {
            return Err("non-finite heavy-flavour projection".into());
        }
        Ok(QqHeavyQuarkLoop {
            epsilon_powers: (0..count).map(|i| i as i32 - 2).collect(),
            bare_weights,
            counterterm,
            bare_interference,
            renormalized_interference,
            helicities,
        })
    }
}
