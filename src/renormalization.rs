//! One-loop HV colour-space poles and UV counterterms for unit g_s and Htt.
//! External spinors and polarizations live in four dimensions; all six colour
//! pairs are ordered (12,13,14,23,24,34), with the incoming legs crossed.
//! The loop factor is 1/(16π²). Results use the MS-bar measure, stripping
//! (4π)^ε exp(−γ_E ε) from the bare loop. The double and single poles and
//! the simple-pole counterterm through ε⁰ also apply in the MadLoop convention.
//!
//! The massive anomalous dimension is from Becher and Neubert, Eq. (10),
//! <https://arxiv.org/abs/0904.1021>. The quark colour algebra and the
//! renormalization constants can also be checked against Appendices A.1–A.3
//! of <https://arxiv.org/abs/2402.03301>. For gg see Eqs. (4.3)–(4.10)
//! of <https://arxiv.org/abs/2312.10015>.

mod api;
mod finite;
pub mod two_loop;
pub mod closed_top_gluon_residue;
#[cfg(test)]
mod tests;
pub use api::{BornAndPoles, HelicityPoles, PoleInterference, born_and_poles};
pub use finite::{VirtualProjection, VirtualProjector, gluon_publication, madloop_to_msbar};

use crate::amplitude::{C64, GG_COLOUR_GRAM, QQBAR_COLOUR_GRAM, colour_inner_product};
use crate::families::Channel;
use crate::kinematics::PhaseSpacePoint;
use std::{array, f64::consts::PI};

const CF: f64 = 4. / 3.;
const CA: f64 = 3.;
const TF: f64 = 0.5;
const LOOP_FACTOR: f64 = 1. / (16. * PI * PI);
const ZERO: C64 = C64::new(0., 0.);
const ZETA_3: f64 = 1.202_056_903_159_594_2;

fn beta_0(n_light: u32) -> f64 {
    (11. * CA - 4. * TF * f64::from(n_light)) / 3.
}

/// The two amplitude vectors multiply ε⁻² and ε⁻¹. The quark basis is
/// (octet,singlet), the gluon basis is (TᵃTᵇ,TᵇTᵃ,δᵃᵇ1). The complex
/// interference is 2⟨Born|pole⟩ summed over colours, at fixed external spin.
pub struct InfraredPoles<const N: usize> {
    pub double: [C64; N],
    pub single: [C64; N],
    pub double_interference: C64,
    pub single_interference: C64,
    pub colour_correlated_born: [f64; 6],
}

/// Universal colour-dipole weights at one real physical point and scale.
pub struct PoleOperator {
    kinematic: [C64; 6],
    n_light: u32,
}

impl PoleOperator {
    pub fn new(point: &PhaseSpacePoint, mu_squared: f64, n_light: u32) -> Result<Self, String> {
        if !mu_squared.is_finite() || mu_squared <= 0. {
            return Err("the IR scale μ² must be finite and positive".into());
        }
        let gram = point.invariants().gram();
        let l_mu = mu_squared.ln() - 2. * point.top_mass().ln();
        let mixed = |i: usize, j: usize| C64::new(l_mu / 2. - (2. * gram[i][j]).ln(), 0.);
        // For p/m=(cosh u, n sinh u), w−1 splits into two nonnegative
        // terms. It remains resolved for nearly co-moving massive particles.
        let velocity = |leg: usize| {
            let [_, x, y, z] = point.momenta()[leg];
            let length = x.hypot(y).hypot(z);
            let direction = if length > 0. {
                [x / length, y / length, z / length]
            } else {
                [0.; 3]
            };
            (length / point.top_mass(), direction)
        };
        let (r, n) = velocity(2);
        let (s, m) = velocity(3);
        let angular = n.iter().zip(m).map(|(x, y)| (x - y).powi(2)).sum::<f64>();
        let radial = ((r.asinh() - s.asinh()) / 2.).sinh();
        let w_minus_one = 2. * radial.powi(2) + (r * angular) * s / 2.;
        if !w_minus_one.is_finite() || w_minus_one <= 0. {
            return Err(
                "the complex massive cusp requires a top pair above its Coulomb threshold".into(),
            );
        }
        let w = 1. + w_minus_one;
        let sinh_eta = w_minus_one.sqrt() * (2. + w_minus_one).sqrt();
        let eta = (w_minus_one + sinh_eta).ln_1p();
        // β34=η−iπ for two outgoing heavy legs, so −β34 coth β34
        // has positive imaginary part; log(μ²/(−s12−i0)) also has +iπ.
        let cusp = C64::new(-eta * (w / sinh_eta), PI * (w / sinh_eta));
        let kinematic = [
            C64::new(l_mu - (2. * gram[0][1]).ln(), PI),
            mixed(0, 2),
            mixed(0, 3),
            mixed(1, 2),
            mixed(1, 3),
            cusp,
        ];
        if !kinematic
            .iter()
            .all(|v| v.re.is_finite() && v.im.is_finite())
        {
            return Err("a coloured invariant is singular at this physical point".into());
        }
        Ok(Self { kinematic, n_light })
    }

    pub fn qqbar(&self, born: C64) -> InfraredPoles<2> {
        // T_i·T_j |octet>. Incoming q is an outgoing antifundamental.
        let s_channel = [born / 6., ZERO];
        let direct = [born * (-7. / 6.), born * (-2. / 9.)];
        let crossed = [born * (-1. / 3.), born * (2. / 9.)];
        self.apply(
            [born, ZERO],
            &QQBAR_COLOUR_GRAM,
            [s_channel, direct, crossed, crossed, direct, s_channel],
            CF,
            -3. * CF,
        )
    }

    pub fn gg(&self, [a, b]: [C64; 2]) -> InfraredPoles<3> {
        // Apply each T_i·T_j to the ordered matrix chains. The −1/(2N)
        // term and the trace in Σ T^c X T^c = tr(X)1/2 − X/(2N)
        // generate a singlet even though the input has none.
        let s12 = [a * (-CA / 2.), b * (-CA / 2.), (a + b) * (-0.25)];
        let adjacent = [a * (-CA / 2.), ZERO, b * 0.25];
        let exchanged = [ZERO, b * (-CA / 2.), a * 0.25];
        let s34 = [a / 6., b / 6., (a + b) * (-0.25)];
        self.apply(
            [a, b, ZERO],
            &GG_COLOUR_GRAM,
            [s12, adjacent, exchanged, exchanged, adjacent, s34],
            CA,
            -beta_0(self.n_light),
        )
    }

    fn apply<const N: usize>(
        &self,
        born: [C64; N],
        gram: &[[f64; N]; N],
        charged: [[C64; N]; 6],
        beam_casimir: f64,
        beam_gamma: f64,
    ) -> InfraredPoles<N> {
        // Z = Γ'_0/(4ε²) + Γ_0/(2ε) in units αs/(4π).
        // γ_cusp^(0)=4, γ_Q^(0)=−2 CF. Both beam legs have the same flavour.
        let double = born.map(|a| a * (-2. * beam_casimir * LOOP_FACTOR));
        let single = array::from_fn(|c| {
            let mut value = born[c] * (beam_gamma - 2. * CF);
            for (weight, charge) in self.kinematic.iter().zip(&charged) {
                value += *weight * charge[c] * 2.;
            }
            value * LOOP_FACTOR
        });
        let colour_correlated_born = charged.map(|v| colour_inner_product(&born, gram, &v).re);
        InfraredPoles {
            double_interference: colour_inner_product(&born, gram, &double) * 2.,
            single_interference: colour_inner_product(&born, gram, &single) * 2.,
            double,
            single,
            colour_correlated_born,
        }
    }
}

/// αs renormalization with a single massive top quark and n_light massless
/// flavours. Both choices use on-shell heavy mass, Yukawa, and residues.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum TopCoupling {
    /// αs(n_light), top vacuum polarization subtracted at zero momentum.
    Decoupled,
    /// MS-bar αs(n_light+1).
    Active,
}

/// Coefficients of amplitude UV additions in powers ε⁻², ε⁻¹, ε⁰, ε¹, ε².
/// The second weight multiplies m d/dm acting only on internal Born
/// propagators, with momenta, external wavefunctions and Htt held fixed.
pub struct UvCounterterms {
    pub born: [f64; 5],
    pub mass_insertion: [f64; 5],
}

fn on_shell_factor(mt: f64, mu_squared: f64) -> Result<[f64; 4], String> {
    if !(mt.is_finite() && mt > 0. && mu_squared.is_finite() && mu_squared > 0.) {
        return Err("the UV scale μ² and top mass must be finite and positive".into());
    }
    let l = mu_squared.ln() - 2. * mt.ln();
    // A=exp(γε)Γ(1+ε)(μ²/m²)^ε through ε³ for a simple pole.
    Ok([
        1.,
        l,
        l * l / 2. + PI * PI / 12.,
        l.powi(3) / 6. + l * PI * PI / 12. - ZETA_3 / 3.,
    ])
}

fn closed_top_weights(channel: Channel, a: [f64; 4], coupling: TopCoupling) -> [f64; 4] {
    array::from_fn(|k| {
        let za = match coupling {
            TopCoupling::Decoupled => a[k],
            TopCoupling::Active => f64::from(k == 0),
        };
        let zg = if channel == Channel::Gg { a[k] } else { 0. };
        (4. / 3.) * TF * (za - zg)
    })
}

/// Complete coefficient of n_h=1 in the UV addition to the *amplitude*,
/// including 1/(16π²), multiplying the Born at orders ε⁻² through ε².
/// The heavy gluon residue cancels top decoupling in the gg channel.
pub fn closed_top_counterterm(
    channel: Channel,
    mt: f64,
    mu_squared: f64,
    coupling: TopCoupling,
) -> Result<[f64; 5], String> {
    let h = closed_top_weights(channel, on_shell_factor(mt, mu_squared)?, coupling);
    Ok([
        0.,
        h[0] * LOOP_FACTOR,
        h[1] * LOOP_FACTOR,
        h[2] * LOOP_FACTOR,
        h[3] * LOOP_FACTOR,
    ])
}

impl UvCounterterms {
    pub fn new(
        channel: Channel,
        mt: f64,
        mu_squared: f64,
        n_light: u32,
        coupling: TopCoupling,
    ) -> Result<Self, String> {
        let a = on_shell_factor(mt, mu_squared)?;
        let heavy = closed_top_weights(channel, a, coupling);
        let mut born = [0.; 5];
        let mut mass_insertion = [0.; 5];
        for k in 0..4 {
            // δZm = δZQ = −CF A(3−2ε)/(ε(1−2ε)).
            let mass = -CF
                * (0..=k)
                    .map(|j| [3., 4., 8., 16.][j] * a[k - j])
                    .sum::<f64>();
            // The two Yukawa and external-top-field contributions add. The
            // product of two external √Zg contributes δZg once in gg.
            let light_coupling = if k == 0 { -beta_0(n_light) } else { 0. };
            born[k + 1] = LOOP_FACTOR * (2. * mass + heavy[k] + light_coupling);
            mass_insertion[k + 1] = LOOP_FACTOR * mass;
        }
        Ok(Self {
            born,
            mass_insertion,
        })
    }

    /// Add the complete counterterm to a bare fixed-helicity amplitude in
    /// the same MS-bar loop normalization. Colour components are independent.
    pub fn renormalize<const N: usize>(
        &self,
        bare: &[[C64; N]; 5],
        born: &[C64; N],
        mass_insertion: &[C64; N],
    ) -> [[C64; N]; 5] {
        array::from_fn(|k| {
            array::from_fn(|c| {
                bare[k][c] + born[c] * self.born[k] + mass_insertion[c] * self.mass_insertion[k]
            })
        })
    }
}
