//! Two-loop amplitudes with a closed light quark and a closed top quark.
//! In qq̄ the two open fermion lines require one gluon coupling each and
//! the two closed loops require at least two each. This exhausts g_s⁶.
//! With H on the open top line, the two vacuum polarizations occur in both
//! orders on the s-channel propagator. With H on the closed top triangle,
//! the light bubble dresses either gluon entering that triangle.
mod bank;
use crate::{
    amplitude::{
        C64, ClosedTopScalars, GG_COLOUR_GRAM, GgBorn, QqBorn, QqHeavyQuarkProjection,
        colour_inner_product, massive_vacuum_coefficients, open_line_top_coefficients,
    },
    families::Channel,
    renormalization::{TopCoupling, closed_top_counterterm},
    transport::{BubbleValues, reconstructed_dimension_taylor},
};
pub use bank::{OrderedFermionMasters, gg_open_line_master_keys, qqbar_master_keys};
use serde::Serialize;
use std::{array, f64::consts::PI};
use symbolica::prelude::RealLike;

/// Both one-loop factors start at ε⁻¹ and are supplied through ε².
/// Their product therefore determines the two-loop answer through ε¹.
pub const POWERS: [i32; 6] = [-4, -3, -2, -1, 0, 1];
const EULER: f64 = 0.577_215_664_901_532_9;
const LOOP: f64 = 0.5 / (16. * PI * PI);
const ZERO: C64 = C64 { re: 0., im: 0. };
type Simple = [C64; 4];

/// Raw timelike B0(s;0,0), d^Dk/(iπ^(D/2)), with s in units of mt².
pub struct MasslessBubbleSpectrum {
    pub s_over_mt_squared: f64,
    /// Rows at ε⁻¹, ε⁰, ε¹, ε². The massless off-shell bubble has a simple UV pole.
    pub coefficients: [C64; 4],
}
impl MasslessBubbleSpectrum {
    pub fn from_transport(b: &BubbleValues) -> Result<Self, String> {
        let mut coefficients = [ZERO; 4];
        for (i, value) in coefficients.iter_mut().enumerate() {
            let c = b
                .coefficient(i as i32 - 1)
                .ok_or("incomplete massless bubble spectrum")?;
            *value = C64::new(c.re.to_f64(), c.im.to_f64());
        }
        Ok(Self {
            s_over_mt_squared: b.x.to_f64(),
            coefficients,
        })
    }

    /// Exact solution of dB(s)/ds = −ε B(s)/s between two positive
    /// timelike virtualities. Both endpoints share the Feynman branch.
    pub fn at_virtuality(&self, target: f64) -> Result<Self, String> {
        if !target.is_finite()
            || target <= 0.
            || !same(self.s_over_mt_squared, self.s_over_mt_squared)
            || !self.coefficients.iter().all(finite)
        {
            return Err(
                "positive finite timelike virtualities and finite bubble coefficients are required"
                    .into(),
            );
        }
        let l = self.s_over_mt_squared.ln() - target.ln();
        let exponential = [1., l, l * l / 2., l * l * l / 6.];
        let coefficients = array::from_fn(|n| {
            (0..=n).fold(ZERO, |a, k| a + self.coefficients[n - k] * exponential[k])
        });
        Ok(Self {
            s_over_mt_squared: target,
            coefficients,
        })
    }
}

/// The open-H gg class uses the massive scalar basis A0, B0(s), C0(0,0,s),
/// all with internal top mass one and the raw RustFlow measure.
pub struct MassiveGluonSpectrum {
    pub s_over_mt_squared: f64,
    /// Laurent orders ε⁻¹, ε⁰, ε¹, ε², each in the stated column order.
    pub coefficients: [[C64; 3]; 4],
}

#[derive(Debug, Serialize)]
pub struct QqHelicity {
    pub helicities: [i8; 4],
    /// Coefficient of the same octet as the Born.
    pub bare_amplitude: [C64; 6],
    pub renormalized_amplitude: [C64; 6],
    pub bare_interference: [C64; 6],
    pub renormalized_interference: [C64; 6],
}
#[derive(Debug, Serialize)]
pub struct QqMixedFermions {
    pub epsilon_powers: [i32; 6],
    pub n_light: u32,
    /// Born, closed-H triangle metric current, triangle momentum current.
    /// These weights are per one light flavour and one closed top.
    pub bare_weights_per_light_flavour: [[C64; 3]; 6],
    pub renormalized_weights_per_light_flavour: [[C64; 3]; 6],
    /// Complex 2⟨M0|M2⟩ summed over SU(3) colours and all helicities.
    pub bare_interference: [C64; 6],
    pub renormalized_interference: [C64; 6],
    pub helicities: [QqHelicity; 16],
}
#[derive(Debug, Serialize)]
pub struct GgHelicity {
    pub helicities: [i8; 4],
    /// Coefficients of T^a T^b and T^b T^a.
    pub bare_amplitudes: [[C64; 2]; 6],
    pub bare_interference: [C64; 6],
}
#[derive(Debug, Serialize)]
pub struct GgOpenLineMixedFermions {
    pub epsilon_powers: [i32; 6],
    pub n_light: u32,
    pub bare_weight_per_light_flavour: [C64; 6],
    pub bare_interference: [C64; 6],
    pub helicities: [GgHelicity; 16],
}

fn same(x: f64, y: f64) -> bool {
    x.is_finite() && y.is_finite() && x > 0. && (x - y).abs() <= 128. * f64::EPSILON * x.max(1.)
}
fn finite(z: &C64) -> bool {
    z.re.is_finite() && z.im.is_finite()
}
fn scale(mt: f64, mu2: f64) -> Result<[f64; 4], String> {
    if !mt.is_finite() || mt <= 0. || !mu2.is_finite() || mu2 <= 0. {
        return Err("positive finite top mass and μ² required".into());
    }
    let l = EULER + mu2.ln() - 2. * mt.ln();
    Ok([LOOP, LOOP * l, LOOP * l * l / 2., LOOP * l * l * l / 6.])
}

fn factor<const N: usize>(
    dimensions: &[[f64; N]; 4],
    masters: &[[C64; N]; 4],
    scale: [f64; 4],
) -> Simple {
    array::from_fn(|n| {
        let mut value = ZERO;
        for (j, row) in dimensions.iter().enumerate().take(n + 1) {
            for k in 0..=n - j {
                for i in 0..N {
                    value += masters[n - j - k][i] * (row[i] * scale[k]);
                }
            }
        }
        value
    })
}
fn bubble_factor(
    c: &[f64; 5],
    b: &MasslessBubbleSpectrum,
    x: f64,
    k: [f64; 4],
) -> Result<Simple, String> {
    if !same(b.s_over_mt_squared, x) || !b.coefficients.iter().all(finite) {
        return Err("massless bubble must match the current timelike virtuality".into());
    }
    Ok(factor(
        &array::from_fn(|i| [c[i]]),
        &b.coefficients.map(|z| [z]),
        k,
    ))
}
fn product(a: Simple, b: Simple) -> [C64; 6] {
    array::from_fn(|n| {
        let mut sum = ZERO;
        for (i, ai) in a.iter().enumerate() {
            if let Some(j) = n.checked_sub(i + 2).filter(|&j| j < 4) {
                sum += *ai * b[j];
            }
        }
        sum
    })
}
fn weights(
    p_s: Simple,
    p_u: Simple,
    p_h: Simple,
    metric: Simple,
    momentum: Simple,
) -> [[C64; 3]; 6] {
    let twice = product(p_s, p_h);
    let both = array::from_fn(|i| p_s[i] + p_u[i]);
    let a = product(both, metric);
    let b = product(both, momentum);
    array::from_fn(|i| [twice[i] * 2., a[i], b[i]])
}

pub struct MixedFermionProjection {
    light: [f64; 5],
    light_gluon: [f64; 5],
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn physical_bubble_evolution_preserves_branch_and_uncorrelated_loop_order() {
        let b = MasslessBubbleSpectrum {
            s_over_mt_squared: 3.,
            coefficients: [
                C64::new(1., 0.),
                C64::new(0.4, PI),
                C64::new(-2., 5.),
                C64::new(2., -4.),
            ],
        };
        let c = b.at_virtuality(11.).unwrap();
        let back = c.at_virtuality(3.).unwrap();
        for (v, w) in back.coefficients.into_iter().zip(b.coefficients) {
            assert!((v - w).norm_squared() < 2e-29);
        }
        let t = product(b.coefficients, b.coefficients);
        assert_eq!(t[0], ZERO);
        assert_eq!(t[1], ZERO);
        assert_eq!(t[2], C64::new(1., 0.));
        assert_eq!(t[3], b.coefficients[1] * 2.);
        assert!(
            (t[4] - (b.coefficients[1] * b.coefficients[1] + b.coefficients[2] * 2.))
                .norm_squared()
                < 1e-28
        );
        assert!(b.at_virtuality(-1.).is_err());
    }
}
impl MixedFermionProjection {
    /// Read the reconstructed light-quark trace and triangle coefficients once.
    pub fn prepare() -> Result<Self, String> {
        let light = reconstructed_dimension_taylor(
            include_str!("../../data/reductions/bubble-reconstruction.json"),
            "vacuum_polarization",
        )
        .map_err(|e| e.to_string())?;
        let triangle = reconstructed_dimension_taylor(
            include_str!("../../data/reductions/gluon-triangle-reconstruction.json"),
            "gluon_triangle",
        )
        .map_err(|e| e.to_string())?;
        Ok(Self {
            light,
            light_gluon: array::from_fn(|i| light[i] + triangle[i]),
        })
    }

    /// Complete qq̄ two-closed-fermion coefficient proportional to n_l n_h,
    /// with n_h=1. Use n_light=5 for the physical process, or 1 for the
    /// flavour coefficient. Couplings g_s=|Htt|=1, external states in HV.
    /// The calculation keeps both Feynman factors at +i0 before interference.
    pub fn qqbar(
        &self,
        born: &QqBorn,
        light_s: &MasslessBubbleSpectrum,
        light_u: &MasslessBubbleSpectrum,
        heavy: &ClosedTopScalars,
        mu_squared: f64,
        n_light: u32,
    ) -> Result<QqMixedFermions, String> {
        let [s, u, _] = born.closed_top_invariants;
        let k = scale(born.top_mass, mu_squared)?;
        let p_s = bubble_factor(&self.light, light_s, s, k)?;
        let p_u = bubble_factor(&self.light, light_u, u, k)?;
        let heavy_loop = QqHeavyQuarkProjection::prepare(born.closed_top_invariants)?.evaluate(
            born,
            heavy,
            mu_squared,
            TopCoupling::Decoupled,
        )?;
        if heavy_loop.bare_weights.len() != 5 {
            return Err("the massive triangle and vacuum masters are required through ε²".into());
        }
        let component =
            |c: usize| -> Simple { array::from_fn(|n| heavy_loop.bare_weights[n + 1][c]) };
        let p_h = component(0);
        let metric = component(1);
        let momentum = component(2);
        let bare = weights(p_s, p_u, p_h, metric, momentum);
        // The mixed UV addition is 2 c_h M_l + 2 c_l M_h + 2 c_l c_h M0.
        // This is exactly obtained by subtracting each scalar polarization:
        // MS-bar for a light loop, zero momentum for a decoupled heavy loop.
        let c_h = closed_top_counterterm(
            Channel::Qqbar,
            born.top_mass,
            mu_squared,
            TopCoupling::Decoupled,
        )?;
        let mut r_s = p_s;
        let mut r_u = p_u;
        r_s[0].re += LOOP * 4. / 3.;
        r_u[0].re += LOOP * 4. / 3.;
        let r_h = array::from_fn(|n| p_h[n] + c_h[n + 1]);
        let ren = weights(r_s, r_u, r_h, metric, momentum);
        let count = f64::from(n_light);
        let helicities = array::from_fn(|i| {
            let h = &born.helicities[i];
            let apply = |row: [C64; 3]| {
                (h.amplitude * row[0]
                    + h.heavy_triangle_currents[0] * row[1]
                    + h.heavy_triangle_currents[1] * row[2])
                    * count
            };
            let bare_amplitude = bare.map(apply);
            let renormalized_amplitude = ren.map(apply);
            let interfere = |a: C64| h.amplitude.conj() * a * 4.; // 2 times octet norm 2
            QqHelicity {
                helicities: h.helicities,
                bare_amplitude,
                renormalized_amplitude,
                bare_interference: bare_amplitude.map(interfere),
                renormalized_interference: renormalized_amplitude.map(interfere),
            }
        });
        let bare_interference = array::from_fn(|n| {
            helicities
                .iter()
                .fold(ZERO, |s, h| s + h.bare_interference[n])
        });
        let renormalized_interference = array::from_fn(|n| {
            helicities
                .iter()
                .fold(ZERO, |s, h| s + h.renormalized_interference[n])
        });
        if !bare_interference
            .iter()
            .chain(&renormalized_interference)
            .all(finite)
        {
            return Err("non-finite mixed two-loop interference".into());
        }
        Ok(QqMixedFermions {
            epsilon_powers: POWERS,
            n_light,
            bare_weights_per_light_flavour: bare,
            renormalized_weights_per_light_flavour: ren,
            bare_interference,
            renormalized_interference,
            helicities,
        })
    }

    /// Bare one-particle-reducible gg class with H on the open top line.
    /// Let P_i denote the polarization and W_i the gauge-completed sum of
    /// the corresponding three-gluon vertex and polarization times the
    /// tree three-gluon tensor. The two bubble orders and the two
    /// triangle–bubble assignments give W_l P_h + W_h P_l. Each W
    /// multiplies the same transverse commutator for all physical helicities.
    pub fn gg_open_line(
        &self,
        born: &GgBorn,
        light: &MasslessBubbleSpectrum,
        heavy: &MassiveGluonSpectrum,
        mu_squared: f64,
        n_light: u32,
    ) -> Result<GgOpenLineMixedFermions, String> {
        let s = born.s_hat / born.top_mass.powi(2);
        if !same(s, heavy.s_over_mt_squared) || !heavy.coefficients.iter().flatten().all(finite) {
            return Err(
                "massive gg masters must match the timelike top-pair production point".into(),
            );
        }
        let k = scale(born.top_mass, mu_squared)?;
        let p_l = bubble_factor(&self.light, light, s, k)?;
        let w_l = bubble_factor(&self.light_gluon, light, s, k)?;
        let polar = massive_vacuum_coefficients(s)?;
        let vertex = open_line_top_coefficients(s)?;
        let p_h = factor(
            &array::from_fn(|i| [polar[i][0], polar[i][1], 0.]),
            &heavy.coefficients,
            k,
        );
        let w_h = factor(&array::from_fn(|i| vertex[i]), &heavy.coefficients, k);
        let a = product(w_l, p_h);
        let b = product(w_h, p_l);
        let weight = array::from_fn(|n| a[n] + b[n]);
        let helicities = array::from_fn(|i| {
            let h = &born.helicities[i];
            let tree = [h.amplitudes[0], h.amplitudes[1], ZERO];
            let z = weight.map(|t| t * h.light_quark_current * f64::from(n_light));
            let bare_amplitudes = z.map(|v| [v, -v]);
            let bare_interference =
                z.map(|v| colour_inner_product(&tree, &GG_COLOUR_GRAM, &[v, -v, ZERO]) * 2.);
            GgHelicity {
                helicities: h.helicities,
                bare_amplitudes,
                bare_interference,
            }
        });
        let bare_interference = array::from_fn(|n| {
            helicities
                .iter()
                .fold(ZERO, |a, h| a + h.bare_interference[n])
        });
        if !bare_interference.iter().all(finite) {
            return Err("non-finite mixed gg interference".into());
        }
        Ok(GgOpenLineMixedFermions {
            epsilon_powers: POWERS,
            n_light,
            bare_weight_per_light_flavour: weight,
            bare_interference,
            helicities,
        })
    }
}
