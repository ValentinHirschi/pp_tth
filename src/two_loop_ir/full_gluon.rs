//! Full-flavour gluon-fusion poles for SU(3), five light flavours and one
//! massive on-shell top in the decoupled coupling. The amplitude expansion is
//! in a=αs^(5)(μ)/(4π). Colour vectors are ordered (TᵃTᵇ,TᵇTᵃ,δᵃᵇ1).
//! The unaveraged signed interference 2⟨M⁰|M²⟩ has the Born dimension.
//! M=ZH in the minimal IR subtraction scheme. This is the Born–two-loop
//! interference. At μ=m_t the first three poles agree in the five- and
//! six-flavour couplings of Chen et al.; at the simple pole
//! V₂[−1]₅−V₂[−1]₆=−8 C_A T_F n_h π² B/9. See Becher and Neubert
//! <https://arxiv.org/abs/0904.1021>, Ferroglia et al. <https://arxiv.org/abs/0907.4791>
//! and the gluon colour operator in Chen et al. <https://arxiv.org/abs/2202.02913>.
use super::{C64, CA, CF, TF, ZERO};
use crate::{
    amplitude::{GG_COLOUR_GRAM, GgBorn, colour_inner_product, evanescent_spin_states},
    kinematics::{Invariants, PhaseSpacePoint},
};
use serde::Serialize;
use std::{array, f64::consts::PI};

pub mod abelian;
pub mod colour;
mod cusp;
mod flavours;
mod hard;
mod live;
pub mod evanescent;
pub use flavours::{GluonFlavourComponents, gluon_flavour_components};
#[cfg(test)]
mod tests;
pub use hard::{
    GluonPoleUncertainty, GluonUncertainties, NativeGluonHardDiagnostics, ProjectedGluonHard,
    SuppliedGluonHard, full_gluon_poles_from_amplitude, full_gluon_poles_from_virtual,
    full_gluon_poles_with_input,
};
pub use live::{ComputedOneLoop, PoleError, PoleErrors, full_gluon_poles_at_event};

const N_LIGHT: f64 = 5.;
const BETA0: f64 = (11. * CA - 4. * TF * N_LIGHT) / 3.;
const GAMMA_PRIME: f64 = -8. * CA;
const CUSP1: f64 = CA * (268. / 9. - 4. * PI * PI / 3.) - 80. * TF * N_LIGHT / 9.;
const ZETA3: f64 = 1.202_056_903_159_594_2;
/// Ordered coefficients of (TᵃTᵇ,TᵇTᵃ,δᵃᵇ1) for the two incoming gluons.
pub type GluonColourVector = [C64; 3];
use GluonColourVector as Vector;

fn dot(tree: &Vector, v: &Vector) -> C64 {
    colour_inner_product(tree, &GG_COLOUR_GRAM, v) * 2.
}

/// Colour-blind quantities at one physical kinematic point. η>0 is the
/// relative top-pair rapidity. The timelike cusp is β=η−iπ on the Feynman sheet.
struct SoftMatrix {
    eta: f64,
    coth: f64,
    log_s: C64,
    log_direct: C64,
    log_cross_ratio: f64,
    heavy_cusp1: C64,
    three_parton: C64,
}

impl SoftMatrix {
    fn new(p: &PhaseSpacePoint, mu_squared: f64) -> Result<Self, String> {
        if !mu_squared.is_finite() || mu_squared <= 0. {
            return Err("μ² must be finite and positive".into());
        }
        let k = p.invariants();
        let mt = p.top_mass();
        // cosh(η)-1 = 2 sinh²((u−v)/2) + sinh u sinh v |n−m|²/2.
        // This retains the Coulomb singularity for nearly comoving heavy legs.
        let velocity = |leg: usize| {
            let [_, x, y, z] = p.momenta()[leg];
            let len = x.hypot(y).hypot(z);
            (
                len / mt,
                if len == 0. {
                    [0.; 3]
                } else {
                    [x / len, y / len, z / len]
                },
            )
        };
        let (r, n) = velocity(2);
        let (s, m) = velocity(3);
        let angular = n.iter().zip(m).map(|(a, b)| (a - b).powi(2)).sum::<f64>();
        let delta = 2. * (((r.asinh() - s.asinh()) / 2.).sinh()).powi(2) + 0.5 * (angular * r) * s;
        if !delta.is_finite() || delta <= 0. {
            return Err("the massive soft matrix requires a top pair above threshold".into());
        }
        let eta = 2. * (0.5 * delta).sqrt().asinh();
        let direct = (-k.t13).ln_1p() + (-k.t24).ln_1p();
        let cross = (-k.t14).ln_1p() + (-k.t23).ln_1p();
        let (heavy_cusp1, three_parton) = cusp::timelike(eta);
        let out = Self {
            eta,
            coth: 1. / eta.tanh(),
            log_s: C64::new(k.s12.ln() + 2. * mt.ln() - mu_squared.ln(), -PI),
            log_direct: C64::new(direct - k.s12.ln(), PI),
            log_cross_ratio: direct - cross,
            heavy_cusp1,
            three_parton,
        };
        if ![
            out.eta,
            out.coth,
            out.log_s.re,
            out.log_direct.re,
            out.log_cross_ratio,
            out.heavy_cusp1.re,
            out.heavy_cusp1.im,
            out.three_parton.re,
            out.three_parton.im,
        ]
        .iter()
        .all(|v| v.is_finite())
        {
            return Err("singular gluon-channel soft kinematics".into());
        }
        Ok(out)
    }

    /// In the singlet, antisymmetric-octet, symmetric-octet basis the two
    /// fixed mixing matrices are those of Chen et al. Eq. (8).
    fn apply(
        &self,
        [a, b, c]: Vector,
        cusp: f64,
        heavy_cusp: C64,
        legs: f64,
        three: C64,
    ) -> Vector {
        let u = [c + (a + b) / (2. * CA), (a - b) * 0.5, (a + b) * 0.5];
        let diagonal = self.log_s * (CA * cusp) + heavy_cusp * CF + legs;
        let octet = (self.log_direct * cusp - heavy_cusp) * (CA / 2.);
        let v = cusp * self.log_cross_ratio;
        let w = three * self.log_cross_ratio;
        let x = u[0] * diagonal + u[1] * (w * (CA / 2.) + v * 0.5);
        let y = u[1] * (diagonal + octet - v * (CA / 4.))
            + u[0] * (-w * CA + v)
            + u[2] * (v * (CA * CA - 4.) / (4. * CA));
        let z = u[2] * (diagonal + octet - v * (CA / 4.)) + u[1] * (v * CA / 4.);
        [z + y, z - y, x - z / CA]
    }

    fn gamma0(&self, v: Vector) -> Vector {
        self.apply(
            v,
            4.,
            C64::new(self.eta, -PI) * (4. * self.coth),
            -2. * BETA0 - 4. * CF,
            ZERO,
        )
    }

    fn gamma1(&self, v: Vector) -> Vector {
        // Ahrens et al., arXiv:1003.5827, Appendix A.
        let gluon = CA * CA * (-692. / 27. + 11. * PI * PI / 18. + 2. * ZETA3)
            + CA * TF * N_LIGHT * (256. / 27. - 2. * PI * PI / 9.)
            + 4. * CF * TF * N_LIGHT;
        let top =
            CF * CA * (-98. / 9. + 2. * PI * PI / 3. - 4. * ZETA3) + CF * TF * N_LIGHT * 40. / 9.;
        self.apply(
            v,
            CUSP1,
            self.heavy_cusp1,
            2. * (gluon + top),
            self.three_parton * 4.,
        )
    }

    /// Born part of Z₂ through ε⁻², retaining all colour off-diagonals.
    fn upper(&self, tree: Vector) -> [Vector; 3] {
        let g = self.gamma0(tree);
        let gg = self.gamma0(g);
        [
            tree.map(|b| b * (GAMMA_PRIME * GAMMA_PRIME / 32.)),
            array::from_fn(|i| (g[i] - tree[i] * (1.5 * BETA0)) * (GAMMA_PRIME / 8.)),
            array::from_fn(|i| {
                (gg[i] - g[i] * (2. * BETA0)) / 8. - tree[i] * (2. * CA * CUSP1 / 16.)
            }),
        ]
    }
}

#[derive(Serialize)]
pub struct FullGluonHelicity {
    pub helicities: [i8; 4],
    pub born: f64,
    /// ε⁻⁴, ε⁻³, and the Born part of ε⁻². Append (Γ₀'/4) H¹[0] to
    /// the third row for the full ε⁻² colour amplitude.
    pub universal_upper_colour: [Vector; 3],
    /// Γ₁B/4 before terms proportional to the one-loop hard amplitude.
    pub universal_single_colour: Vector,
    /// Signed 2<B|(Γ₁/4)₃-parton B> with the massive f₂ correlation.
    /// This can survive for individual helicities even when the spin sum vanishes.
    pub three_parton_single_interference: C64,
    pub double_colour: Option<Vector>,
    pub single_colour: Option<Vector>,
    pub interference: FullGluonInterference,
}

#[derive(Clone, Serialize)]
pub struct FullGluonInterference {
    pub born: f64,
    pub fourth: C64,
    pub third: C64,
    pub double_without_finite_one_loop: C64,
    pub double: Option<C64>,
    pub single_without_one_loop: C64,
    pub single: Option<C64>,
    /// Largest complete power for this spin prescription.
    pub highest_complete_epsilon_power: i32,
}

#[derive(Serialize)]
pub struct FullGluonPoles {
    pub channel: crate::families::Channel,
    pub mu_squared: f64,
    pub top_mass: f64,
    pub higgs_mass: f64,
    pub invariants: Invariants,
    pub n_light: u32,
    pub n_heavy: u32,
    pub normalization: &'static str,
    pub scheme: &'static str,
    pub one_loop_hard_source: Option<&'static str>,
    pub native_one_loop_source: Option<NativeGluonHardDiagnostics>,
    /// Only if the one-loop input was computed in this call: its errors in the poles.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub computed_one_loop: Option<ComputedOneLoop>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub native_cdr_hard: Option<evanescent::EvanescentHard>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub native_cdr_single_uncertainty: Option<GluonPoleUncertainty>,
    pub required_for_hv_single: Option<&'static str>,
    pub required_for_cdr_single: Option<&'static str>,
    pub helicities: [FullGluonHelicity; 16],
    pub hv_spin_sum: FullGluonInterference,
    pub cdr_spin_sum: FullGluonInterference,
}

/// General physical five-flavour soft poles at the requested scale. The
/// quartic and cubic poles use only the Born. A supplied complete one-loop
/// hard interference also determines the double pole in both spin schemes.
/// The simple pole uses Γ₁ B/4 + Γ₀ H¹[0]/2 + Γ₀' H¹[1]/4. Fully resolved
/// finite colour amplitudes fix the middle term. The last term needs the
/// matching HV or CDR positive-order one-loop hard projection.
pub fn full_gluon_poles(
    p: &PhaseSpacePoint,
    mu_squared: f64,
    hard: Option<&ProjectedGluonHard>,
) -> Result<FullGluonPoles, String> {
    let soft = SoftMatrix::new(p, mu_squared)?;
    if let Some(h) = hard {
        h.check(p, mu_squared)?;
    }
    let born = GgBorn::from_point(p)?;
    let helicities = array::from_fn(|i| {
        let h = &born.helicities[i];
        let [a, b] = h.amplitudes;
        let t = [a, b, ZERO];
        let upper = soft.upper(t);
        let v = upper.map(|c| dot(&t, &c));
        let universal_single_colour = soft.gamma1(t).map(|v| v / 4.);
        let colours = hard.and_then(|h| h.colours.as_ref());
        let double_colour =
            colours.map(|h| array::from_fn(|k| upper[2][k] + h.finite[i][k] * (GAMMA_PRIME / 4.)));
        let single_colour = colours.and_then(|h| {
            let h1 = h.epsilon_one.as_ref()?;
            let g = soft.gamma0(h.finite[i]);
            Some(array::from_fn(|k| {
                universal_single_colour[k] + g[k] / 2. + h1[i][k] * (GAMMA_PRIME / 4.)
            }))
        });
        let double = hard.map(|h| v[2] + h.finite[i] * (GAMMA_PRIME / 4.));
        FullGluonHelicity {
            helicities: h.helicities,
            born: h.colour_sum,
            universal_upper_colour: upper,
            universal_single_colour,
            three_parton_single_interference: dot(&t, &soft.apply(t, 0., ZERO, 0., soft.three_parton)),
            double_colour,
            single_colour,
            interference: FullGluonInterference {
                born: h.colour_sum,
                fourth: v[0],
                third: v[1],
                double_without_finite_one_loop: v[2],
                double,
                single_without_one_loop: dot(&t, &universal_single_colour),
                single: single_colour.map(|v| dot(&t, &v)),
                highest_complete_epsilon_power: if single_colour.is_some() {
                    -1
                } else if double.is_some() {
                    -2
                } else {
                    -3
                },
            },
        }
    });
    let hv = FullGluonInterference {
        born: born.spin_colour_sum,
        fourth: helicities
            .iter()
            .fold(ZERO, |a, h| a + h.interference.fourth),
        third: helicities
            .iter()
            .fold(ZERO, |a, h| a + h.interference.third),
        double_without_finite_one_loop: helicities.iter().fold(ZERO, |a, h| {
            a + h.interference.double_without_finite_one_loop
        }),
        double: helicities
            .iter()
            .try_fold(ZERO, |a, h| Some(a + h.interference.double?)),
        single_without_one_loop: helicities
            .iter()
            .fold(ZERO, |a, h| a + h.interference.single_without_one_loop),
        single: helicities
            .iter()
            .try_fold(ZERO, |a, h| Some(a + h.interference.single?)),
        highest_complete_epsilon_power: helicities[0].interference.highest_complete_epsilon_power,
    };
    let mut cdr = hv.clone();
    cdr.single = hard.and_then(|h| {
        let inclusive = h.cdr_epsilon_one?;
        let colours = h.colours.as_ref()?;
        let mixed = born
            .helicities
            .iter()
            .zip(&colours.finite)
            .fold(ZERO, |sum, (row, h)| {
                let [a, b] = row.amplitudes;
                sum + dot(&[a, b, ZERO], &soft.gamma0(*h)) / 2.
            });
        Some(hv.single_without_one_loop + mixed + inclusive * (GAMMA_PRIME / 4.))
    });
    cdr.highest_complete_epsilon_power = if cdr.single.is_some() {
        -1
    } else if cdr.double.is_some() {
        -2
    } else {
        -3
    };
    for state in evanescent_spin_states(p)? {
        let [a, b] = state.amplitudes;
        let t = [a, b, ZERO];
        let upper = soft.upper(t);
        let fourth = dot(&t, &upper[0]);
        let third = dot(&t, &upper[1]);
        cdr.third += fourth * state.weights[0];
        let shift = third * state.weights[0] + fourth * state.weights[1];
        cdr.double_without_finite_one_loop += shift;
        cdr.double = cdr.double.map(|v| v + shift);
        let shift = dot(&t, &upper[2]) * state.weights[0] + third * state.weights[1];
        cdr.single_without_one_loop += shift;
        cdr.single = cdr.single.map(|v| v + shift);
    }
    Ok(FullGluonPoles {
        channel: crate::families::Channel::Gg,
        mu_squared,
        top_mass: p.top_mass(),
        higgs_mass: p.higgs_mass(),
        invariants: p.invariants(),
        n_light: 5,
        n_heavy: 1,
        normalization: "2<Born|two-loop>, coefficient of (alpha_s/(4pi))², SU(3) colours summed, no initial average, inverse mass squared",
        scheme: "five-flavour MS-bar alpha_s^(5)(mu), decoupled massive top, on-shell top mass/Yukawa/residues, MS-bar loop measure, Feynman +i0",
        one_loop_hard_source:hard.map(|h|h.source),
        native_cdr_hard:None,
        native_cdr_single_uncertainty:None,
        native_one_loop_source:None,
        computed_one_loop:None,
        required_for_hv_single:hv.single.is_none().then_some("finite and epsilon^1 one-loop hard amplitudes in all three ordered colours for all 16 HV helicities"),
        required_for_cdr_single:cdr.single.is_none().then_some("finite HV hard colours and the inclusive epsilon^1 coefficient of CDR spin-summed 2<Born|one-loop hard>, including evanescent external gluons"),
        helicities,
        hv_spin_sum: hv,
        cdr_spin_sum: cdr,
    })
}
