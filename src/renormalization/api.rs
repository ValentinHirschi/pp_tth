use super::{InfraredPoles, PoleOperator, TopCoupling, UvCounterterms, ZERO};
use crate::amplitude::{
    C64, GG_COLOUR_GRAM, GgBorn, QQBAR_COLOUR_GRAM, QqBorn, colour_inner_product,
};
use crate::families::Channel;
use crate::kinematics::PhaseSpacePoint;
use serde::Serialize;
use std::array;

/// Spin-resolved or spin-summed result. Each entry sums over all colours
/// without any incoming-state average. The complex entries are 2⟨tree|loop⟩:
/// their real parts enter the cross section; their imaginary parts are signed.
#[derive(Clone, Debug, Default, Serialize)]
pub struct PoleInterference {
    /// Σ_col |M0|².
    pub born: f64,
    /// Σ_col ⟨M0|T_i·T_j|M0⟩ in (12, 13, 14, 23, 24, 34) order.
    pub colour_correlated_born: [f64; 6],
    /// Universal poles of the UV-renormalized loop at ε⁻², ε⁻¹.
    pub ir_poles: [C64; 2],
    /// UV-renormalized minus bare interference at ε⁻² through ε².
    pub uv_counterterm: [C64; 5],
}

#[derive(Clone, Debug, Serialize)]
pub struct HelicityPoles {
    /// (beam 1, beam 2, top, antitop), each +1 or −1.
    pub helicities: [i8; 4],
    #[serde(flatten)]
    pub interference: PoleInterference,
}

#[derive(Clone, Debug, Serialize)]
pub struct BornAndPoles {
    pub channel: Channel,
    pub mu_squared: f64,
    pub n_light: u32,
    pub ir_epsilon_powers: [i32; 2],
    pub uv_epsilon_powers: [i32; 5],
    pub helicities: [HelicityPoles; 16],
    pub sum: PoleInterference,
}

fn project<const N: usize>(
    helicities: [i8; 4],
    born: [C64; N],
    mass_insertion: [C64; N],
    gram: &[[f64; N]; N],
    ir: InfraredPoles<N>,
    uv: &UvCounterterms,
) -> HelicityPoles {
    let tree_norm = colour_inner_product(&born, gram, &born).re;
    let insertion = colour_inner_product(&born, gram, &mass_insertion);
    let uv_counterterm = array::from_fn(|k| {
        (C64::new(tree_norm * uv.born[k], 0.) + insertion * uv.mass_insertion[k]) * 2.
    });
    HelicityPoles {
        helicities,
        interference: PoleInterference {
            born: tree_norm,
            colour_correlated_born: ir.colour_correlated_born,
            ir_poles: [ir.double_interference, ir.single_interference],
            uv_counterterm,
        },
    }
}

/// Complete Born, universal complex IR poles and on-shell UV additions for one
/// channel. Uses αs(n_light) with the top decoupled, HV external helicities,
/// and unit g_s and Htt. Supply μ² in the same units as the squared momenta.
/// For CDR spin sums the ε-dependence of the spin projectors must also be
/// supplied; for example the double pole multiplies the ε term of the Born
/// when forming the CDR single pole.
pub fn born_and_poles(
    channel: Channel,
    point: &PhaseSpacePoint,
    mu_squared: f64,
    n_light: u32,
) -> Result<BornAndPoles, String> {
    let ir = PoleOperator::new(point, mu_squared, n_light)?;
    let uv = UvCounterterms::new(
        channel,
        point.top_mass(),
        mu_squared,
        n_light,
        TopCoupling::Decoupled,
    )?;
    let helicities = match channel {
        Channel::Qqbar => QqBorn::from_point(point)?.helicities.map(|h| {
            project(
                h.helicities,
                [h.amplitude, ZERO],
                [h.internal_mass_insertion, ZERO],
                &QQBAR_COLOUR_GRAM,
                ir.qqbar(h.amplitude),
                &uv,
            )
        }),
        Channel::Gg => GgBorn::from_point(point)?.helicities.map(|h| {
            let [a, b] = h.amplitudes;
            let [da, db] = h.internal_mass_insertion;
            project(
                h.helicities,
                [a, b, ZERO],
                [da, db, ZERO],
                &GG_COLOUR_GRAM,
                ir.gg(h.amplitudes),
                &uv,
            )
        }),
    };
    let mut sum = PoleInterference::default();
    for row in &helicities {
        let h = &row.interference;
        sum.born += h.born;
        for (a, b) in sum
            .colour_correlated_born
            .iter_mut()
            .zip(h.colour_correlated_born)
        {
            *a += b;
        }
        for (a, b) in sum.ir_poles.iter_mut().zip(h.ir_poles) {
            *a += b;
        }
        for (a, b) in sum.uv_counterterm.iter_mut().zip(h.uv_counterterm) {
            *a += b;
        }
    }
    Ok(BornAndPoles {
        channel,
        mu_squared,
        n_light,
        ir_epsilon_powers: [-2, -1],
        uv_epsilon_powers: [-2, -1, 0, 1, 2],
        helicities,
        sum,
    })
}
