//! Two-loop amplitudes with a closed light quark and a closed top quark.
//! In qq̄ the two open fermion lines require one gluon coupling each and
//! the two closed loops require at least two each. This exhausts g_s⁶.
//! With H on the open top line, the two vacuum polarizations occur in both
//! orders on the s-channel propagator. With H on the closed top triangle,
//! the light bubble dresses either gluon entering that triangle.
mod bank;
pub mod closed_higgs;
pub mod complete_gg;
pub mod light_squared;
pub mod light_squared_double_virtual;
mod uncertainty;
use crate::{
    amplitude::{
        C64, ClosedTopScalars, GG_COLOUR_GRAM, GgBorn, QqBorn, QqHeavyQuarkProjection,
        colour_inner_product, massive_vacuum_coefficients, open_line_top_coefficients,
    },
    families::Channel,
    renormalization::{TopCoupling, closed_top_counterterm},
    transport::{BubbleValues, reconstructed_dimension_taylor},
};
pub use bank::{
    OrderedFermionMasters, gg_closed_higgs_compton_master_keys, gg_open_line_master_keys,
    qqbar_master_keys,
};
use serde::Serialize;
use std::{array, f64::consts::PI};
use symbolica::prelude::RealLike;
pub use uncertainty::ScalarErrorBounds;
use uncertainty::{SpinBasis, heavy_variations, light_variations};

/// Both one-loop factors start at ε⁻¹ and are supplied through ε².
/// Their product therefore determines the two-loop answer through ε¹.
pub const POWERS: [i32; 6] = [-4, -3, -2, -1, 0, 1];
const EULER: f64 = 0.577_215_664_901_532_9;
const LOOP: f64 = 0.5 / (16. * PI * PI);
const ZERO: C64 = C64 { re: 0., im: 0. };
type Simple = [C64; 4];

/// Raw B0(x;0,0) on the Feynman sheet, with x in units of mt².
#[derive(Clone, Debug)]
pub struct MasslessBubbleSpectrum {
    pub s_over_mt_squared: f64,
    /// ε^-1, ε^0, ε^1, ε^2.
    pub coefficients: [C64; 4],
    source: std::sync::Arc<BubbleMeasurement>,
}
#[derive(Debug)]
struct BubbleMeasurement {
    x: f64,
    errors: [f64; 4],
}

fn evolution(source: f64, target: f64) -> [C64; 4] {
    let log = |x: f64| C64::new(x.abs().ln(), if x > 0. { -PI } else { 0. });
    let l = log(source) - log(target);
    [C64::new(1., 0.), l, l * l / 2., l * l * l / 6.]
}
impl MasslessBubbleSpectrum {
    /// Independent measured complex coefficients and their absolute errors.
    /// Cloning or evolving this spectrum preserves the four source cells.
    pub fn from_coefficients(
        x: f64,
        coefficients: [C64; 4],
        absolute_errors: [f64; 4],
    ) -> Result<Self, String> {
        if !x.is_finite()
            || x == 0.
            || !coefficients.iter().all(finite)
            || !absolute_errors.iter().all(|e| e.is_finite() && *e >= 0.)
        {
            return Err("a nonzero finite bubble virtuality, finite values and nonnegative absolute errors are required".into());
        }
        Ok(Self {
            s_over_mt_squared: x,
            coefficients,
            source: std::sync::Arc::new(BubbleMeasurement {
                x,
                errors: absolute_errors,
            }),
        })
    }
    pub fn from_transport(b: &BubbleValues) -> Result<Self, String> {
        let leading = b
            .coefficient(-2)
            .ok_or("missing massless bubble double-pole measurement")?;
        let bound = b
            .error(-2)
            .ok_or("missing massless bubble double-pole error")?
            .to_f64();
        let residual = leading.re.to_f64().hypot(leading.im.to_f64());
        if !bound.is_finite()
            || bound < 0.
            || !residual.is_finite()
            || residual > bound * (1. + 8. * f64::EPSILON)
        {
            return Err("the massless bubble transport has an unresolved double pole".into());
        }
        let mut coefficients = [ZERO; 4];
        let mut errors = [0.; 4];
        for n in 0..4 {
            let power = n as i32 - 1;
            let v = b
                .coefficient(power)
                .ok_or("incomplete massless bubble spectrum")?;
            coefficients[n] = C64::new(v.re.to_f64(), v.im.to_f64());
            errors[n] = b
                .error(power)
                .ok_or("missing massless bubble uncertainty")?
                .to_f64();
        }
        Self::from_coefficients(b.x.to_f64(), coefficients, errors)
    }
    /// Exact causal solution B(t)=B(s) exp[ε (log(−s−i0)−log(−t−i0))].
    /// In particular a positive-to-negative continuation subtracts iπ
    /// from the finite coefficient of a unit-residue bubble.
    pub fn at_virtuality(&self, target: f64) -> Result<Self, String> {
        if !target.is_finite()
            || target == 0.
            || !self.s_over_mt_squared.is_finite()
            || self.s_over_mt_squared == 0.
            || !self.coefficients.iter().all(finite)
        {
            return Err("two finite nonzero bubble virtualities required".into());
        }
        let e = evolution(self.s_over_mt_squared, target);
        let coefficients: [C64; 4] =
            array::from_fn(|n| (0..=n).fold(ZERO, |s, k| s + self.coefficients[n - k] * e[k]));
        if !coefficients.iter().all(finite) {
            return Err("massless bubble evolution exceeded the binary64 range".into());
        }
        Ok(Self {
            s_over_mt_squared: target,
            coefficients,
            source: self.source.clone(),
        })
    }
    fn variation(&self, j: usize) -> Simple {
        let e = evolution(self.source.x, self.s_over_mt_squared);
        array::from_fn(|n| {
            if n < j {
                ZERO
            } else {
                e[n - j] * self.source.errors[j]
            }
        })
    }
    pub fn absolute_errors(&self) -> [f64; 4] {
        let v: [Simple; 4] = array::from_fn(|j| self.variation(j));
        array::from_fn(|n| v.iter().map(|row| row[n].norm_squared().sqrt()).sum())
    }
}

/// The open-H gg class uses the massive scalar basis A0, B0(s), C0(0,0,s),
/// all with internal top mass one and the raw RustFlow measure.
pub struct MassiveGluonSpectrum {
    pub s_over_mt_squared: f64,
    /// Laurent orders ε⁻¹, ε⁰, ε¹, ε², each in the stated column order.
    pub coefficients: [[C64; 3]; 4],
    pub absolute_errors: [[f64; 3]; 4],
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
    /// Spin- and colour-summed CDR interference in the native MS-bar measure.
    pub cdr_bare_interference: [C64; 6],
    pub cdr_renormalized_interference: [C64; 6],
    /// Propagated complex scalar absolute errors, including light–heavy products.
    pub bare_scalar_abs_errors: ScalarErrorBounds,
    pub renormalized_scalar_abs_errors: ScalarErrorBounds,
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
pub struct GgOpenProjection {
    pub weight_per_light_flavour: [C64; 6],
    pub hv_interference: [C64; 6],
    pub cdr_interference: [C64; 6],
    pub scalar_abs_errors: ScalarErrorBounds,
    /// A single coefficient of [T^a,T^b] for each physical helicity.
    pub helicity_amplitudes: [[C64; 6]; 16],
    pub helicity_interferences: [[C64; 6]; 16],
}

#[derive(Debug, Serialize)]
pub struct GgOpenLineMixedFermions {
    pub epsilon_powers: [i32; 6],
    pub n_light: u32,
    pub bare_weight_per_light_flavour: [C64; 6],
    pub bare_interference: [C64; 6],
    pub cdr_bare_interference: [C64; 6],
    pub bare_scalar_abs_errors: ScalarErrorBounds,
    pub helicities: [GgHelicity; 16],
    /// Five-flavour UV scheme, with on-shell top mass and decoupled top in α_s.
    pub uv_renormalized: GgOpenProjection,
    /// Minimal infrared subtraction, performed on amplitudes before spin sums.
    pub hard_ms: GgOpenProjection,
    /// W_h multiplying the commutator at ε powers −1,0,1,2. Includes
    /// T_F and 1/(16π²). This is the one-loop mixed simple-pole residue divided by c_l.
    pub one_loop_heavy_open_weight: [C64; 4],
}

fn same(x: f64, y: f64) -> bool {
    x.is_finite()
        && y.is_finite()
        && x != 0.
        && y != 0.
        && x.signum() == y.signum()
        && (x - y).abs() <= 128. * f64::EPSILON * x.abs().max(1.)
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
        return Err("massless bubble must match the gluon virtuality".into());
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
        let b = MasslessBubbleSpectrum::from_coefficients(
            3.,
            [
                C64::new(1., 0.),
                C64::new(0.4, PI),
                C64::new(-2., 5.),
                C64::new(2., -4.),
            ],
            [0.01; 4],
        )
        .unwrap();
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
        let spacelike = b.at_virtuality(-3.).unwrap();
        assert!(spacelike.coefficients[1].im.abs() < 1e-14);
        let returned = spacelike.at_virtuality(3.).unwrap();
        for (v, w) in returned.coefficients.iter().zip(b.coefficients) {
            assert!((*v - w).norm_squared() < 1e-27);
        }
        assert!(b.at_virtuality(0.).is_err());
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
        let heavy_projection = QqHeavyQuarkProjection::prepare(born.closed_top_invariants)?;
        if heavy_projection.validate_inputs(born, heavy)? != 5 {
            return Err("the massive triangle and vacuum masters are required through ε²".into());
        }
        for (c, e) in heavy.coefficients[0].iter().zip(&heavy.absolute_errors[0]) {
            if c.norm_squared().sqrt() > e * (1. + 8. * f64::EPSILON) {
                return Err("massive A0, B0 and C0 must have vanishing ε^-2 coefficient within the supplied scalar uncertainty".into());
            }
        }
        // Power counting fixes the compatible leading row to exactly zero.
        let matrix = array::from_fn(|n| heavy.coefficients[n + 1]);
        let errors = array::from_fn(|n| heavy.absolute_errors[n + 1]);
        let dimensions = array::from_fn(|n| heavy_projection.dimensional_coefficients()[n]);
        let central: [Simple; 3] =
            array::from_fn(|i| factor(&array::from_fn(|n| dimensions[n][i]), &matrix, k));
        let [p_h, metric, momentum] = central;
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
        let spin = SpinBasis::qq(born);
        let cdr_bare_interference = spin.cdr_sum(&bare, count);
        let cdr_renormalized_interference = spin.cdr_sum(&ren, count);
        let dl = light_variations([light_s, light_u], [&self.light, &self.light], k);
        let dh = heavy_variations(&dimensions, &errors, k);
        let combine = |[ls, lu]: [Simple; 2], [ph, m, q]: [Simple; 3]| weights(ls, lu, ph, m, q);
        let bare_scalar_abs_errors = spin.bounds([p_s, p_u], central, &dl, &dh, count, combine);
        let renormalized_scalar_abs_errors = spin.bounds(
            [r_s, r_u],
            [r_h, metric, momentum],
            &dl,
            &dh,
            count,
            combine,
        );
        Ok(QqMixedFermions {
            cdr_bare_interference,
            cdr_renormalized_interference,
            bare_scalar_abs_errors,
            renormalized_scalar_abs_errors,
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
        if !heavy
            .absolute_errors
            .iter()
            .flatten()
            .all(|e| e.is_finite() && *e >= 0.)
        {
            return Err("invalid massive gg scalar uncertainty".into());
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
        let spin = SpinBasis::gg(born)?;
        let count = f64::from(n_light);
        let dl = light_variations([light, light], [&self.light_gluon, &self.light], k);
        let dimensions = array::from_fn(|n| [[polar[n][0], polar[n][1], 0.], vertex[n]]);
        let dh = heavy_variations(&dimensions, &heavy.absolute_errors, k);
        // In gg the heavy field and coupling counterterms cancel in the
        // Born. At mixed order 2 c_l W_h + c_h W_l remains. c_h is the
        // heavy coupling counterterm alone, also the heavy qq Born shift.
        let c_h = closed_top_counterterm(
            Channel::Qqbar,
            born.top_mass,
            mu_squared,
            TopCoupling::Decoupled,
        )?;
        let combine = |[wl, pl]: [Simple; 2], [ph, wh]: [Simple; 2]| {
            let a = product(wl, ph);
            let b = product(pl, wh);
            array::from_fn(|i| [a[i] + b[i]])
        };
        let project = |light_ct: f64, heavy_ct: f64| -> Result<GgOpenProjection, String> {
            let mut pl = p_l;
            pl[0].re += light_ct * LOOP * 4. / 3.;
            let ph = array::from_fn(|n| p_h[n] + c_h[n + 1] * heavy_ct);
            let weight = combine([w_l, pl], [ph, w_h]);
            let amplitudes: [[C64; 6]; 16] = array::from_fn(|i| {
                weight.map(|[z]| z * born.helicities[i].light_quark_current * count)
            });
            let interference: [[C64; 6]; 16] = array::from_fn(|i| {
                let [a, b] = born.helicities[i].amplitudes;
                amplitudes[i].map(|z| {
                    colour_inner_product(&[a, b, ZERO], &GG_COLOUR_GRAM, &[z, -z, ZERO]) * 2.
                })
            });
            let hv = array::from_fn(|n| interference.iter().fold(ZERO, |z, h| z + h[n]));
            if !hv.iter().all(finite) {
                return Err("non-finite mixed gg interference".into());
            }
            Ok(GgOpenProjection {
                weight_per_light_flavour: weight.map(|[z]| z),
                hv_interference: hv,
                cdr_interference: spin.cdr_sum(&weight, count),
                scalar_abs_errors: spin.bounds([w_l, pl], [ph, w_h], &dl, &dh, count, combine),
                helicity_amplitudes: amplitudes,
                helicity_interferences: interference,
            })
        };
        let bare = project(0., 0.)?;
        let helicities = array::from_fn(|i| GgHelicity {
            helicities: born.helicities[i].helicities,
            bare_amplitudes: bare.helicity_amplitudes[i].map(|z| [z, -z]),
            bare_interference: bare.helicity_interferences[i],
        });
        Ok(GgOpenLineMixedFermions {
            cdr_bare_interference: bare.cdr_interference,
            bare_scalar_abs_errors: bare.scalar_abs_errors,
            uv_renormalized: project(2., 1.)?,
            // Γ₀,l/(2ε) = 4 T_F/(3ε) on an amplitude with two external gluons.
            hard_ms: project(1., 1.)?,
            one_loop_heavy_open_weight: w_h,
            epsilon_powers: POWERS,
            n_light,
            bare_weight_per_light_flavour: bare.weight_per_light_flavour,
            bare_interference: bare.hv_interference,
            helicities,
        })
    }
}
