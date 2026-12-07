//! Single light-quark polarization in the gluon exchanged between both
//! incoming on-shell quarks. The external octet current feeds the complete
//! q q̄ → t t̄ H Born, including both open-line Higgs attachments.

use crate::amplitude::{C64, QqBorn};
use serde::Serialize;
use std::{array, f64::consts::PI};
pub const POWERS: [i32; 7] = [-4, -3, -2, -1, 0, 1, 2];
const ZERO: C64 = C64 { re: 0., im: 0. };
const ZETA3: f64 = 1.202_056_903_159_594_2;
const ZETA5: f64 = 1.036_927_755_143_37;

/// The actual octet line carries TᵇTᵃTᵇ. Its C_F term by itself also
/// equals the colour factor of the corresponding singlet form factor.
#[derive(Copy, Clone, Debug, Serialize)]
pub enum VertexColour {
    PhysicalOctet,
    AbelianComponent,
}
impl VertexColour {
    /// Includes the closed quark trace T_F=1/2.
    pub fn factor(self) -> f64 {
        match self {
            Self::PhysicalOctet => -1. / 12.,
            Self::AbelianComponent => 2. / 3.,
        }
    }
}
#[derive(Debug, Serialize)]
pub struct VertexHelicity {
    pub helicities: [i8; 4],
    pub bare_amplitude: [C64; 7],
    pub bubble_subtracted_amplitude: [C64; 7],
    pub bare_interference: [C64; 7],
    pub bubble_subtracted_interference: [C64; 7],
}
#[derive(Debug, Serialize)]
pub struct IncomingQuarkVertex {
    pub epsilon_powers: [i32; 7],
    pub n_light: u32,
    pub colour: VertexColour,
    pub bare_ratio_per_light_flavour: [C64; 7],
    pub bubble_subtracted_ratio_per_light_flavour: [C64; 7],
    pub bare_interference: [C64; 7],
    pub bubble_subtracted_interference: [C64; 7],
    pub helicities: [VertexHelicity; 16],
}

fn series_ratio(num: &[f64], den: &[f64]) -> [f64; 6] {
    let mut r = [0.; 6];
    for n in 0..6 {
        let lower = (1..=n.min(den.len() - 1))
            .map(|k| den[k] * r[n - k])
            .sum::<f64>();
        r[n] = (num.get(n).copied().unwrap_or(0.) - lower) / den[0];
    }
    r
}
fn gamma_series(log: [C64; 6]) -> [C64; 6] {
    let mut exp = [C64::new(1., 0.); 6];
    for n in 1..6 {
        exp[n] = (1..=n).fold(ZERO, |a, k| a + log[k] * exp[n - k] * k as f64) / n as f64;
    }
    exp
}
fn scaled(r: [f64; 6], g: [C64; 6], n: usize) -> C64 {
    (0..=n).fold(ZERO, |a, k| a + g[k] * r[n - k])
}

/// Bare and light-bubble-MS-bar subtracted form factors, before colour,
/// flavour and the two factors 1/(16π²). All input scales are squared.
/// Write a=k², b=(p₁−k)², c=(p₂+k)² and s=(p₁+p₂)². The metric
/// numerator divided by the Born trace is −2s+(D−8)a−2a²/s after
/// scaleless b,c pinches. The longitudinal contraction is b c and its
/// integral vanishes; q_μ times the outer vector vertex cancels likewise.
/// Integrating the light bubble shifts the outer gluon index to 1+ε.
/// For gluon numerator a^j the remaining triangle contributes the gamma
/// ratio G_j=Γ(1+2ε−j)Γ(j−2ε)²/Γ(1+j−3ε), j=0,1,2.
pub fn stripped(s: f64, mu_squared: f64) -> Result<([C64; 7], [C64; 7]), String> {
    if !s.is_finite() || s == 0. || !mu_squared.is_finite() || mu_squared <= 0. {
        return Err("nonzero finite virtuality and positive finite μ² are required".into());
    }
    let l = C64::new(mu_squared.ln() - s.abs().ln(), if s > 0. { PI } else { 0. });
    let zeta = [0., 0., PI * PI / 6., ZETA3, PI.powi(4) / 90., ZETA5];
    let mut log_one = [ZERO; 6];
    let mut log_two = [ZERO; 6];
    log_one[1] = l;
    log_two[1] = l * 2.;
    for n in 2..6 {
        let i = n as i32;
        let a = (-1.0_f64).powi(i) + 2. - 2.0_f64.powi(i);
        let b = (-1.0_f64).powi(i) + 2. + (-2.0_f64).powi(i) + 2.0_f64.powi(i) - 3.0_f64.powi(i);
        log_one[n] = C64::new(a * zeta[n] / n as f64, 0.);
        log_two[n] = C64::new(b * zeta[n] / n as f64, 0.);
    }
    // −2 G0 +(D−8)G1−2G2 times the transverse light-quark bubble.
    // The denominator below is (3−2ε)(1−2ε)(2−3ε)(1−3ε).
    let two = series_ratio(&[4., -10., 16., -22., 12.], &[6., -43., 107., -108., 36.]);
    let one = series_ratio(&[-2., 1., -2.], &[1., -2.]);
    let (g2, g1) = (gamma_series(log_two), gamma_series(log_one));
    let mut bare = [ZERO; 7];
    let mut subtracted = [ZERO; 7];
    for n in 0..6 {
        bare[n + 1] = scaled(two, g2, n);
        // Subtraction of the light vacuum pole +4/(3ε) multiplies the
        // same one-loop outer vertex. Other process counterterms are separate.
        subtracted[n + 1] = bare[n + 1] + scaled(one, g1, n) * (4. / 3.);
    }
    Ok((bare, subtracted))
}
pub fn evaluate(
    born: &QqBorn,
    mu_squared: f64,
    n_light: u32,
    colour: VertexColour,
) -> Result<IncomingQuarkVertex, String> {
    let (bare, subtracted) = stripped(born.s_hat, mu_squared)?;
    let prefactor = colour.factor() / (16. * PI * PI).powi(2);
    let bare = bare.map(|v| v * prefactor);
    let subtracted = subtracted.map(|v| v * prefactor);
    let n = f64::from(n_light);
    let helicities = array::from_fn(|i| {
        let h = &born.helicities[i];
        VertexHelicity {
            helicities: h.helicities,
            bare_amplitude: bare.map(|v| v * h.amplitude * n),
            bubble_subtracted_amplitude: subtracted.map(|v| v * h.amplitude * n),
            bare_interference: bare.map(|v| v * (2. * h.colour_sum * n)),
            bubble_subtracted_interference: subtracted.map(|v| v * (2. * h.colour_sum * n)),
        }
    });
    Ok(IncomingQuarkVertex {
        epsilon_powers: POWERS,
        n_light,
        colour,
        bare_ratio_per_light_flavour: bare,
        bubble_subtracted_ratio_per_light_flavour: subtracted,
        bare_interference: bare.map(|v| v * (2. * born.spin_colour_sum * n)),
        bubble_subtracted_interference: subtracted.map(|v| v * (2. * born.spin_colour_sum * n)),
        helicities,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn light_bubble_subtraction_and_octet_colour() {
        let (bare, sub) = stripped(-1., 1.).unwrap();
        assert!((bare[1].re - 2. / 3.).abs() < 2e-15);
        assert!((sub[1].re + 2.).abs() < 2e-15);
        let target = 16. * (4085. / 2592. + 23. * PI * PI / 432. + ZETA3 / 36.);
        assert!((sub[4].re - target).abs() < 2e-13);
        assert_eq!(
            VertexColour::AbelianComponent.factor() / VertexColour::PhysicalOctet.factor(),
            -8.
        );
        assert!(stripped(0., 1.).is_err());
    }
}
