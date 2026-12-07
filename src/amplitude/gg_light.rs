use std::array;

use serde::Serialize;

use super::{
    C64, GG_COLOUR_GRAM, GgBorn,
    light::{ORDERS, scalar_weight, taylor_coefficients},
};
use crate::transport::{BubbleValues, bubble_coefficient, reconstructed_coefficient};

/// The two quark triangles and the gluon self energy share the commutator
/// [Tᵃ,Tᵇ], the same bubble and a single gauge-invariant spin structure.
#[derive(Clone, Debug)]
pub struct GgLightQuarkProjection {
    taylor: [f64; 5],
}

#[derive(Clone, Debug, Serialize)]
pub struct GgVirtualHelicity {
    pub helicities: [i8; 4],
    /// Laurent coefficient first, then the two ordered generator products.
    pub bare_amplitudes: [[C64; 2]; 5],
    pub renormalized_amplitudes: [[C64; 2]; 5],
    /// Complex 2⟨Born|loop⟩, including the sum over SU(3) colours.
    pub bare_interference: [C64; 5],
    pub renormalized_interference: [C64; 5],
}

#[derive(Clone, Debug, Serialize)]
pub struct GgLightQuarkLoop {
    pub epsilon_powers: [i32; 5],
    pub mu_squared: f64,
    pub n_light: u32,
    pub bare_weight: [C64; 5],
    pub master_weight_abs_error: [f64; 5],
    pub bare_interference: [C64; 5],
    pub renormalized_interference: [C64; 5],
    pub helicities: [GgVirtualHelicity; 16],
}

impl GgLightQuarkProjection {
    /// Both scalar coefficients come from independent finite-field fits. For
    /// physical polarizations choose a transverse X with X²=−1. Contracting
    /// the triangle with (p1−p2) projects Tr[(p1/−p2/)l/X/(l/+p1/)X/(l/+q/)].
    /// The pinches with zero external virtuality vanish. Tensor bubble moments
    /// of z=(l+p1)² survive. With the bubble normalized to one, the first
    /// two moments are −s/2 and Ds²/[4(D−1)]. The triangle projects to
    /// 2D(D−3)/[(D−2)(D−1)] and the self-energy to −2(D−2)/(D−1).
    /// Their sum 2(D−4)/[(D−2)(D−1)] retains a finite amplitude when
    /// multiplied by the UV-divergent bubble.
    pub fn prepare() -> Result<Self, String> {
        let taylor = taylor_coefficients(|d, s| {
            let bubble =
                bubble_coefficient("vacuum_polarization", d, s).map_err(|e| e.to_string())?;
            let triangle = reconstructed_coefficient(
                include_str!("../../reduction/fixtures/gluon-triangle-reconstruction.json"),
                "gluon_triangle",
                d,
                s,
            )
            .map_err(|e| e.to_string())?;
            Ok(bubble + triangle)
        })?;
        Ok(Self { taylor })
    }

    pub fn dimensional_coefficients(&self) -> &[f64; 5] {
        &self.taylor
    }

    /// Bare loop and MS-bar UV-renormalized projection, retaining the
    /// collinear light-flavour single pole on the two external gluons.
    /// The on-shell massless-quark contribution to gluon LSZ is scaleless.
    pub fn evaluate(
        &self,
        born: &GgBorn,
        bubble: &BubbleValues,
        mu_squared: f64,
        n_light: u32,
    ) -> Result<GgLightQuarkLoop, String> {
        let weight = scalar_weight(
            &self.taylor,
            born.s_hat,
            born.top_mass,
            bubble,
            mu_squared,
            n_light,
        )?;
        let colour = GG_COLOUR_GRAM[0][0] - GG_COLOUR_GRAM[0][1];
        let helicities = array::from_fn(|i| {
            let h = &born.helicities[i];
            let [a, b] = h.amplitudes;
            let overlap = (a - b).conj() * (2.0 * colour);
            let commutator = weight.values.map(|w| w * h.light_quark_current);
            let bare_amplitudes = commutator.map(|w| [w, -w]);
            let mut renormalized_amplitudes = bare_amplitudes;
            renormalized_amplitudes[1][0] += a * weight.counterterm;
            renormalized_amplitudes[1][1] += b * weight.counterterm;
            let bare_interference = commutator.map(|w| overlap * w);
            let mut renormalized_interference = bare_interference;
            renormalized_interference[1].re += 2.0 * h.colour_sum * weight.counterterm;
            GgVirtualHelicity {
                helicities: h.helicities,
                bare_amplitudes,
                renormalized_amplitudes,
                bare_interference,
                renormalized_interference,
            }
        });
        let bare_interference = array::from_fn(|j| {
            helicities
                .iter()
                .fold(C64::default(), |v, h| v + h.bare_interference[j])
        });
        let renormalized_interference = array::from_fn(|j| {
            helicities
                .iter()
                .fold(C64::default(), |v, h| v + h.renormalized_interference[j])
        });
        if !bare_interference
            .iter()
            .chain(&renormalized_interference)
            .all(|v| v.re.is_finite() && v.im.is_finite())
        {
            return Err("non-finite gg light-quark projection".into());
        }
        Ok(GgLightQuarkLoop {
            epsilon_powers: ORDERS,
            mu_squared,
            n_light,
            bare_weight: weight.values,
            master_weight_abs_error: weight.errors,
            bare_interference,
            renormalized_interference,
            helicities,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::amplitude::LightQuarkProjection;

    #[test]
    fn reconstructed_weights_keep_the_evanescent_commutator() {
        let q = LightQuarkProjection::prepare().unwrap();
        let g = GgLightQuarkProjection::prepare().unwrap();
        let q = q.dimensional_coefficients();
        let g = g.dimensional_coefficients();
        assert_eq!(q[0], -4.0 / 3.0);
        assert_eq!(g[0], 0.0);
        assert_eq!(g[1], -2.0 / 3.0);
        // The analytic transverse Dirac trace predicts Cgg / Cqq =
        // −(D−4)/(D−2)² = ε/[2(1−ε)²] to all orders.
        for (order, value) in g.iter().enumerate() {
            let expected = (1..=order)
                .map(|j| j as f64 * q[order - j] / 2.0)
                .sum::<f64>();
            assert!((value - expected).abs() < 1e-14);
        }
    }
}
