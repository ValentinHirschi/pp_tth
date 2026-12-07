//! Abelian C_F T_F n_l term of the two-loop massless gluon polarization,
//! inserted in the s-channel q q̄ → t t̄ H Born. The quark loop contains an
//! exchanged internal gluon. The two self energies carry C_F T_F. The
//! alternating vertex carries (C_F−C_A/2)T_F. Its C_F T_F projection
//! completes the conserved Abelian current. The remaining −C_A T_F/2
//! vertex term has a longitudinal contraction and combines with the
//! other non-Abelian vacuum graphs. Tr(1)=4 throughout.

use crate::{
    amplitude::{C64, QqBorn},
    transport::MasterSolution,
};
use serde::Serialize;
use std::{array, f64::consts::PI};
use symbolica::prelude::{Rational, RealLike};
use symbolica_amflow::Precision;

pub const POWERS: [i32; 7] = [-4, -3, -2, -1, 0, 1, 2];
const EULER: f64 = 0.577_215_664_901_532_9;
const ZETA3: f64 = 1.202_056_903_159_594_2;
const ZERO: C64 = C64 { re: 0., im: 0. };
const COLOUR: f64 = (4. / 3.) * 0.5;
const LOOP: f64 = COLOUR / ((16. * PI * PI) * (16. * PI * PI));

/// Five-line integrated Feynman corner, no exp(γ ε) per loop, top mass
/// set to one. Its lowest power is ε⁰ and its mass dimension is −2−4ε.
#[derive(Clone, Debug)]
pub struct MasslessKiteSpectrum {
    pub s_over_mt_squared: f64,
    pub coefficients: [C64; 3],
}
impl MasslessKiteSpectrum {
    pub fn from_transport(s: f64, values: &MasterSolution) -> Result<Self, String> {
        if values.coefficients.len() < 7
            || values.coefficients[..7].iter().any(|r| r.len() != 1)
            || !s.is_finite()
            || s == 0.
        {
            return Err(
                "connected kite requires one master at a nonzero point, ε^-4 through ε²".into(),
            );
        }
        let coefficients = array::from_fn(|i| {
            let v = &values.coefficients[i + 4][0];
            C64::new(v.re.to_f64(), v.im.to_f64())
        });
        Ok(Self {
            s_over_mt_squared: s,
            coefficients,
        })
    }
    /// Evaluate the dimensionally regulated triangle-IBP gamma boundary,
    /// independent from a native AMF source for the connected integral.
    pub fn from_gamma(s: f64) -> Result<Self, String> {
        let q = Rational::try_from(s).map_err(|e| e.to_string())?;
        let p = Precision::decimal(55).map_err(|e| e.to_string())?;
        let c = super::massless_propagator::gamma_coefficients(&q, p).map_err(|e| e.to_string())?;
        Ok(Self {
            s_over_mt_squared: s,
            coefficients: c.map(|v| C64::new(v.re.to_f64(), v.im.to_f64())),
        })
    }
    /// Exact one-scale transport, retaining the upper-half-plane Feynman
    /// continuation when moving from spacelike to timelike momentum.
    pub fn at_virtuality(&self, s: f64) -> Result<Self, String> {
        let a = self.s_over_mt_squared;
        if !a.is_finite()
            || a == 0.
            || !s.is_finite()
            || s == 0.
            || !self.coefficients.iter().all(finite)
        {
            return Err("finite kite data and two nonzero virtualities required".into());
        }
        let log = |x: f64| C64::new(x.abs().ln(), if x > 0. { -PI } else { 0. });
        let l = (log(a) - log(s)) * 2.;
        let evolution = [C64::new(1., 0.), l, l * l * 0.5];
        Ok(Self {
            s_over_mt_squared: s,
            coefficients: array::from_fn(|n| {
                (0..=n).fold(ZERO, |sum, i| sum + self.coefficients[n - i] * evolution[i]) * (a / s)
            }),
        })
    }
}

fn finite(v: &C64) -> bool {
    v.re.is_finite() && v.im.is_finite()
}

#[derive(Debug, Serialize)]
pub struct AbelianHelicity {
    pub helicities: [i8; 4],
    pub bare_amplitude: [C64; 7],
    pub renormalized_amplitude: [C64; 7],
    pub bare_interference: [C64; 7],
    pub renormalized_interference: [C64; 7],
}
#[derive(Debug, Serialize)]
pub struct AbelianQuarkCurrent {
    pub epsilon_powers: [i32; 7],
    pub n_light: u32,
    /// Includes C_F T_F/(16π²)², with unit g_s, for a single massless flavour.
    pub bare_ratio_per_light_flavour: [C64; 7],
    pub renormalized_ratio_per_light_flavour: [C64; 7],
    pub bare_interference: [C64; 7],
    pub renormalized_interference: [C64; 7],
    pub helicities: [AbelianHelicity; 16],
}

fn exponential(l: C64) -> [C64; 5] {
    let mut result = [C64::new(1., 0.); 5];
    for n in 1..5 {
        result[n] = result[n - 1] * l / (n as f64);
    }
    result
}

/// Massless propagator masters at Euclidean s=−1, with μ²=1 and the
/// two-loop MS-bar measure exp(2γ ε). Returns P=B² at ε⁻² through ε²
/// and U=S/s at ε⁻¹ through ε³. At other invariants multiply both
/// Laurent series by exp[2ε log(μ²/(−s−i0))].
/// Here S/s=−Γ(1+2ε)Γ(1−ε)³/[4ε(1−2ε)(1−3ε/2)(1−3ε)Γ(1−3ε)]
/// before inserting the MS-bar exponential.
pub fn pinch_series() -> ([f64; 5], [f64; 5]) {
    let zeta = [0., 0., PI * PI / 6., ZETA3, PI.powi(4) / 90.];
    let mut log_p = [0.; 5];
    let mut log_u = [0.; 5];
    for n in 1..5 {
        let i = n as i32;
        let two = 2.0_f64.powi(i);
        let three = 3.0_f64.powi(i);
        log_p[n] = 2. * (two + ((-1.0_f64).powi(i) + 2. - two) * zeta[n]) / (n as f64);
        log_u[n] = (two + 1.5_f64.powi(i) + three + ((-2.0_f64).powi(i) + 3. - three) * zeta[n])
            / (n as f64);
    }
    let exp = |log: [f64; 5], leading: f64| {
        let mut out = [leading; 5];
        for n in 1..5 {
            out[n] = (1..=n).map(|k| k as f64 * log[k] * out[n - k]).sum::<f64>() / (n as f64);
        }
        out
    };
    (exp(log_p, 1.), exp(log_u, -0.25))
}

/// Dimensionally regulated scalar multiplier stripped of C_F T_F,
/// (16π²)^−2 and n_l. It includes the two MS-bar exponential measures.
/// For K=k−p,L=l−p the contracted vertex trace is
/// 4(D−2){−(D−4)[(k·l)(K·L)+(k·K)(l·L)]+(D−8)(k·L)(l·K)}.
/// Each quark self-energy trace is 4(D−2)²[2(k·l)(k·K)−k²(l·K)].
/// Their net longitudinal contraction vanishes. After the factor
/// −1/[(D−1)s], the transverse reduction is
/// 2(D−2)/(D−1) [4(D²−12D+26)/(D−4) U−(D−7)P+2sJ].
pub fn bare_form_factor(
    kite: &MasslessKiteSpectrum,
    mu_squared_over_mt_squared: f64,
) -> Result<[C64; 7], String> {
    let s = kite.s_over_mt_squared;
    if s == 0.
        || !s.is_finite()
        || !kite.coefficients.iter().all(finite)
        || mu_squared_over_mt_squared <= 0.
        || !mu_squared_over_mt_squared.is_finite()
    {
        return Err("finite kite, nonzero momentum and positive finite scale required".into());
    }
    let (p, u) = pinch_series();
    let coefficient =
        |row: &[f64; 5], n: i32, lowest: i32| row.get((n - lowest) as usize).copied().unwrap_or(0.);
    // 4(D²−12D+26)/(D−4) = 12/ε−16−8ε; −(D−7)=3+2ε.
    let pinches: [f64; 5] = array::from_fn(|i| {
        let n = i as i32 - 2;
        12. * coefficient(&u, n + 1, -1)
            - 16. * coefficient(&u, n, -1)
            - 8. * coefficient(&u, n - 1, -1)
            + 3. * coefficient(&p, n, -2)
            + 2. * coefficient(&p, n - 1, -2)
    });
    let l = C64::new(
        mu_squared_over_mt_squared.ln() - s.abs().ln(),
        if s > 0. { PI } else { 0. },
    );
    let scaled = exponential(l * 2.);
    let from_raw = exponential(C64::new(2. * (EULER + mu_squared_over_mt_squared.ln()), 0.));
    let combined: [C64; 5] = array::from_fn(|n| {
        let mut v = (0..=n).fold(ZERO, |acc, k| acc + scaled[k] * pinches[n - k]);
        if n >= 2 {
            for k in 0..=n - 2 {
                v += from_raw[k] * kite.coefficients[n - 2 - k] * (2. * s);
            }
        }
        v
    });
    let mut result = [ZERO; 7];
    for n in 0..5 {
        for k in 0..=n {
            let rational = if k == 0 {
                4. / 3.
            } else {
                -4. / 9. * (2.0_f64 / 3.).powi(k as i32 - 1)
            };
            result[n + 2] += combined[n - k] * rational;
        }
    }
    Ok(result)
}

/// qq̄ s-channel insertion for the Abelian single-closed-light-quark
/// current. The MS-bar correlator contact counterterm is +2/ε. The full
/// qq̄ process has additional C_F T_F n_l amplitudes in other topologies.
pub fn evaluate(
    born: &QqBorn,
    kite: &MasslessKiteSpectrum,
    mu_squared: f64,
    n_light: u32,
) -> Result<AbelianQuarkCurrent, String> {
    let s = born.s_hat / born.top_mass.powi(2);
    if (kite.s_over_mt_squared - s).abs() > 128. * f64::EPSILON * s.max(1.) {
        return Err("scalar and Born s/mt² disagree".into());
    }
    let bare = bare_form_factor(kite, mu_squared / born.top_mass.powi(2))?.map(|v| v * LOOP);
    let mut ren = bare;
    ren[3].re += 2. * LOOP;
    let n = f64::from(n_light);
    let helicities = array::from_fn(|i| {
        let b = &born.helicities[i];
        AbelianHelicity {
            helicities: b.helicities,
            bare_amplitude: bare.map(|v| v * b.amplitude * n),
            renormalized_amplitude: ren.map(|v| v * b.amplitude * n),
            bare_interference: bare.map(|v| v * (2. * b.colour_sum * n)),
            renormalized_interference: ren.map(|v| v * (2. * b.colour_sum * n)),
        }
    });
    Ok(AbelianQuarkCurrent {
        epsilon_powers: POWERS,
        n_light,
        bare_ratio_per_light_flavour: bare,
        renormalized_ratio_per_light_flavour: ren,
        bare_interference: bare.map(|v| v * (2. * born.spin_colour_sum * n)),
        renormalized_interference: ren.map(|v| v * (2. * born.spin_colour_sum * n)),
        helicities,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vector_correlator_contact_term_and_physical_cut() {
        let space = MasslessKiteSpectrum::from_gamma(-1.).unwrap();
        let positive = space.at_virtuality(9.).unwrap();
        let f = bare_form_factor(&positive, 9.).unwrap();
        assert!(f[..3].iter().all(|v| v.norm_squared() < 1e-24));
        assert!((f[3].re + 2.).abs() < 1e-13);
        assert!(f[3].im.abs() < 1e-13);
        assert!((f[4].re - (16. * ZETA3 - 55. / 3.)).abs() < 2e-12);
        assert!((f[4].im + 4. * PI).abs() < 2e-12);
        let round_trip = positive.at_virtuality(-1.).unwrap();
        for (got, want) in round_trip.coefficients.iter().zip(space.coefficients) {
            assert!((*got - want).norm_squared() < 1e-22);
        }
    }
}
