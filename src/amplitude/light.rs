use std::{array, f64::consts::PI};

use serde::Serialize;
use symbolica::prelude::*;

use super::{C64, QqBorn};
use crate::transport::{BubbleValues, bubble_coefficient};

pub(super) const ORDERS: [i32; 5] = [-2, -1, 0, 1, 2];
const EULER_GAMMA: f64 = 0.577_215_664_901_532_9;
const T_F: f64 = 0.5;

/// Taylor coefficients of the transverse massless-fermion loop reduction,
/// per T_F n_l. The reconstructed map includes the fermion-loop sign. The
/// transverse projector is (g_μν − q_μ q_ν/s)/[(D−1)s]. Its rank-two
/// numerator before reduction is Tr[γ^μ l/ γ^ν(l/+q/)], Tr(1)=4.
#[derive(Clone, Debug)]
pub struct LightQuarkProjection {
    taylor: [f64; 5],
}

/// Coefficients include g_s²/(16π²) at g_s=1. Helicity amplitudes multiply
/// the same octet tensor as the Born. Interferences are 2 Re(M₀* M₁),
/// summed over SU(3) colours with no incoming average.
#[derive(Clone, Debug, Serialize)]
pub struct VirtualHelicity {
    pub helicities: [i8; 4],
    pub bare_amplitude: [C64; 5],
    pub renormalized_amplitude: [C64; 5],
    pub bare_interference: [f64; 5],
    pub renormalized_interference: [f64; 5],
    /// 2 Im⟨Born|loop⟩, common to bare and renormalized results.
    pub imaginary_interference: [f64; 5],
}

#[derive(Clone, Debug, Serialize)]
pub struct LightQuarkLoop {
    /// Applies to every Laurent array in this result.
    pub epsilon_powers: [i32; 5],
    pub n_light: u32,
    pub mu_squared: f64,
    /// Complex multiplier of the full Born amplitude, common to all helicities.
    pub bare_ratio: [C64; 5],
    pub renormalized_ratio: [C64; 5],
    /// Propagated absolute RustFlow scalar errors in the ratio, before
    /// binary64 rounding in the final projection.
    pub master_ratio_abs_error: [f64; 5],
    /// Interferences summed over spin and colour.
    pub bare_interference: [f64; 5],
    pub renormalized_interference: [f64; 5],
    pub imaginary_interference: [f64; 5],
    pub helicities: [VirtualHelicity; 16],
}

impl LightQuarkProjection {
    /// Read the actual finite-field fit and differentiate its rational function
    /// exactly at D=4−2ε. A residual invariant or singular coefficient is an error.
    pub fn prepare() -> Result<Self, String> {
        let taylor = taylor_coefficients(|d, x| {
            bubble_coefficient("vacuum_polarization", d, x).map_err(|e| e.to_string())
        })?;
        Ok(Self { taylor })
    }

    /// Coefficients of ε⁰,…,ε⁴ before scale, flavour and coupling factors.
    pub fn dimensional_coefficients(&self) -> &[f64; 5] {
        &self.taylor
    }

    /// Contract one shared RustFlow master B(s/mt²) with all 16 Born helicities.
    /// M₁ᵇ/M₀ = n_l T_F C(D) exp[ε(γ_E + ln(μ²/mt²))] B / (16π²).
    /// The sole n_l counterterm at this order is the MS-bar renormalization
    /// of the two powers of g_s, +4 n_l T_F/(3ε) in the same loop units.
    /// External fermions and the top mass/Yukawa are on shell.
    pub fn evaluate(
        &self,
        born: &QqBorn,
        bubble: &BubbleValues,
        mu_squared: f64,
        n_light: u32,
    ) -> Result<LightQuarkLoop, String> {
        let ScalarWeight {
            values: bare_ratio,
            errors: master_ratio_abs_error,
            counterterm,
        } = scalar_weight(
            &self.taylor,
            born.s_hat,
            born.top_mass,
            bubble,
            mu_squared,
            n_light,
        )?;
        let mut renormalized_ratio = bare_ratio;
        renormalized_ratio[1].re += counterterm;
        let bare_interference = bare_ratio.map(|c| 2.0 * born.spin_colour_sum * c.re);
        let renormalized_interference =
            renormalized_ratio.map(|c| 2.0 * born.spin_colour_sum * c.re);
        let imaginary_interference = bare_ratio.map(|c| 2.0 * born.spin_colour_sum * c.im);
        let helicities = array::from_fn(|i| {
            let b = &born.helicities[i];
            VirtualHelicity {
                helicities: b.helicities,
                bare_amplitude: bare_ratio.map(|r| b.amplitude * r),
                renormalized_amplitude: renormalized_ratio.map(|r| b.amplitude * r),
                bare_interference: bare_ratio.map(|r| 2.0 * b.colour_sum * r.re),
                renormalized_interference: renormalized_ratio.map(|r| 2.0 * b.colour_sum * r.re),
                imaginary_interference: bare_ratio.map(|r| 2.0 * b.colour_sum * r.im),
            }
        });
        if !bare_interference
            .iter()
            .chain(&renormalized_interference)
            .all(|v| v.is_finite())
        {
            return Err("non-finite q qbar virtual projection".into());
        }
        Ok(LightQuarkLoop {
            epsilon_powers: ORDERS,
            n_light,
            mu_squared,
            bare_ratio,
            renormalized_ratio,
            master_ratio_abs_error,
            bare_interference,
            renormalized_interference,
            imaginary_interference,
            helicities,
        })
    }
}

pub(super) fn taylor_coefficients(
    dimension_weight: impl FnOnce(&Atom, &Atom) -> Result<Atom, String>,
) -> Result<[f64; 5], String> {
    let eps = symbol!("pp_tth::projection_eps");
    let epsilon = Atom::var(eps);
    let d = Atom::num(4) - &epsilon * 2;
    let x = Atom::var(symbol!("pp_tth::projection_x"));
    let mut derivative = dimension_weight(&d, &x)?;
    let mut taylor = [0.0; 5];
    for (order, c) in taylor.iter_mut().enumerate() {
        let at_zero = derivative.replace(eps).with(Atom::num(0));
        *c = f64::try_from(at_zero)
            .map_err(|e| format!("invalid ε^{order} light-quark weight: {e}"))?;
        if !c.is_finite() {
            return Err(format!("non-finite ε^{order} light-quark weight"));
        }
        derivative = derivative.derivative(eps) / Atom::num((order + 1) as i64);
    }
    Ok(taylor)
}

pub(super) struct ScalarWeight {
    pub values: [C64; 5],
    pub errors: [f64; 5],
    pub counterterm: f64,
}

pub(super) fn scalar_weight(
    taylor: &[f64; 5],
    s_hat: f64,
    top_mass: f64,
    bubble: &BubbleValues,
    mu_squared: f64,
    n_light: u32,
) -> Result<ScalarWeight, String> {
    if !(mu_squared.is_finite() && mu_squared > 0.0) {
        return Err("μ² must be finite and positive".into());
    }
    let x = s_hat / top_mass.powi(2);
    if (bubble.x.to_f64() - x).abs() > 64.0 * f64::EPSILON * x {
        return Err("the bubble and the Born have different s/mt²".into());
    }
    let mut master = [C64::default(); 5];
    let mut error = [0.0; 5];
    for (i, power) in ORDERS.into_iter().enumerate() {
        let c = bubble
            .coefficient(power)
            .ok_or_else(|| format!("missing integral at ε^{power}"))?;
        let e = bubble
            .error(power)
            .ok_or_else(|| format!("missing integral error at ε^{power}"))?;
        master[i] = C64::new(c.re.to_f64(), c.im.to_f64());
        error[i] = e.to_f64();
        if !(master[i].re.is_finite()
            && master[i].im.is_finite()
            && error[i].is_finite()
            && error[i] >= 0.0)
        {
            return Err(format!("invalid bubble coefficient or error at ε^{power}"));
        }
    }
    let log_scale = EULER_GAMMA + mu_squared.ln() - 2.0 * top_mass.ln();
    let common = f64::from(n_light) * T_F / (16.0 * PI * PI);
    let mut exp = [1.0; 5];
    for i in 1..exp.len() {
        exp[i] = exp[i - 1] * log_scale / i as f64;
    }
    let prefactor: [f64; 5] =
        array::from_fn(|i| common * (0..=i).map(|j| taylor[j] * exp[i - j]).sum::<f64>());
    let bare_ratio: [C64; 5] =
        array::from_fn(|i| (0..=i).fold(C64::default(), |r, j| r + master[i - j] * prefactor[j]));
    let master_ratio_abs_error = array::from_fn(|i| {
        (0..=i)
            .map(|j| error[i - j] * prefactor[j].abs())
            .sum::<f64>()
    });
    Ok(ScalarWeight {
        values: bare_ratio,
        errors: master_ratio_abs_error,
        counterterm: common * (4.0 / 3.0),
    })
}
