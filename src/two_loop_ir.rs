//! Infrared poles of the UV-renormalized two-loop tt̄H amplitude linear in
//! the number of massless Dirac flavours. The expansion parameter is
//! a=αs/(4π). Results are coefficients of a² with the unit-coupling Born
//! normalization, i.e. 2⟨M⁰|M²⟩, summed over colours without an initial
//! average. Multiply by (16π²)⁻² for the native g_s=|Htt|=1 loop convention.
//! Like the Born, interferences have units of inverse mass squared.
//!
//! The top mass, Yukawa and residue are on shell, with a decoupled top in
//! the MS-bar coupling. The pure-pole colour operator M=ZH has physical
//! +i0 phases. Z₂ and Γ follow <https://arxiv.org/abs/0904.1021> and
//! <https://arxiv.org/abs/2202.02913>, Eqs. (7)–(12). The non-dipole
//! two-loop functions carry no light-flavour coefficient.

use crate::{
    amplitude::{
        C64, GG_COLOUR_GRAM, GgBorn, QqBorn, colour_inner_product, evanescent_spin_states,
    },
    families::Channel,
    kinematics::PhaseSpacePoint,
    renormalization::PoleOperator,
};
use serde::Serialize;
use std::{array, f64::consts::PI};

mod uv;
pub use uv::{LightUvCounterterms, LightUvInsertions};

const CA: f64 = 3.;
const CF: f64 = 4. / 3.;
const TF: f64 = 0.5;
const BETA0_PURE: f64 = 11. * CA / 3.;
const BETA0_LIGHT: f64 = -4. * TF / 3.;
const CUSP1_LIGHT: f64 = -80. * TF / 9.;
const REMOVE_LOOP_FACTOR: f64 = 16. * PI * PI;
const ZERO: C64 = C64::new(0., 0.);

/// Finite 2⟨M⁰|H¹⟩ at zero light flavours, for all 16 physical gluon
/// helicities in GgBorn order. Strip a; use the MS-bar e^(γε) measure
/// and minimal IR subtraction. With a four-dimensional external Born this
/// equals the finite UV-renormalized interference in the same measure.
/// Set include_closed_top for the physical coefficient of n_l at n_h=1.
/// A hard input omitting closed tops instead gives the pure n_l monomial.
pub struct GluonHardInput {
    pub include_closed_top: bool,
    pub helicities: [C64; 16],
}

impl GluonHardInput {
    /// Derive the zero-light, one-top finite hard interference from the
    /// normal native full-virtual result at the same event. Five explicit
    /// massless-loop terms are removed with the reduced light form factor.
    pub fn from_full_virtual(
        point: &PhaseSpacePoint,
        full: &crate::calculator::FullVirtualResult,
    ) -> Result<Self, String> {
        let m = &full.amplitude;
        let k = point.invariants();
        if m.channel != Channel::Gg
            || m.n_light != 5
            || k.coordinates() != full.invariants.coordinates()
            || k.higgs_mass_squared != full.invariants.higgs_mass_squared
            || k.signed_volume != full.invariants.signed_volume
            || m.helicities.len() != 16
        {
            return Err("the zero-light gg hard input requires a full five-flavour result at this oriented event".into());
        }
        let finite = m
            .epsilon_powers
            .iter()
            .position(|&p| p == 0)
            .ok_or("the two-loop gg single pole needs the one-loop finite coefficient")?;
        let born = GgBorn::from_point(point)?;
        let w = light_hard(Channel::Gg, born.s_hat, m.mu_squared)[0];
        let mut helicities = [ZERO; 16];
        for ((h, one), out) in born
            .helicities
            .iter()
            .zip(&m.helicities)
            .zip(&mut helicities)
        {
            if one.helicities != h.helicities
                || (one.born - h.colour_sum).abs()
                    > 128. * f64::EPSILON * h.colour_sum.max(f64::MIN_POSITIVE)
            {
                return Err(
                    "one-loop hard input and two-loop Born helicities or masses differ".into(),
                );
            }
            let [a, b] = h.amplitudes;
            let j = h.light_quark_current;
            let overlap = colour_inner_product(&[a, b, ZERO], &GG_COLOUR_GRAM, &[j, -j, ZERO]) * 2.;
            *out = *one
                .hard_interference
                .get(finite)
                .ok_or("incomplete one-loop finite helicity")?
                * REMOVE_LOOP_FACTOR
                - overlap * w * f64::from(m.n_light);
        }
        Ok(Self {
            include_closed_top: true,
            helicities,
        })
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct LightPoleInterference {
    pub born: f64,
    /// Powers −4, −3, −2, per one light flavour.
    pub higher_poles: [C64; 3],
    /// Known contribution at ε⁻¹ independent of the zero-light one-loop hard
    /// input. The complete result is single_without_gluon_hard +
    /// gluon_hard_weight * 2⟨M⁰|H¹(n_l=0)⟩.
    pub single_without_gluon_hard: C64,
    pub gluon_hard_weight: f64,
    /// Present when the complete single pole is determined.
    pub single: Option<C64>,
}

#[derive(Clone, Debug, Serialize)]
pub struct LightPoleHelicity {
    pub helicities: [i8; 4],
    #[serde(flatten)]
    pub interference: LightPoleInterference,
}

#[derive(Serialize)]
pub struct TwoLoopLightPoles {
    pub channel: Channel,
    pub mu_squared: f64,
    /// Physical number multiplying these per-flavour coefficients.
    pub physical_light_flavours: u32,
    /// Meaningful for a supplied gluon hard function. The other terms are
    /// independent of closed tops and of n_l².
    pub closed_top_in_gluon_hard: Option<bool>,
    pub helicities: [LightPoleHelicity; 16],
    pub hv_spin_sum: LightPoleInterference,
    /// Conventional-dimensional spin sum, including the ε-dependence of the
    /// external Born and light hard current.
    pub cdr_spin_sum: LightPoleInterference,
}

/// Absolute ε⁻³ coefficient per light flavour, divided by the Born. All
/// ε⁻⁴ coefficients linear in light flavour vanish. These two leading
/// powers need no loop amplitudes; they apply to HV and to the CDR spin sum.
pub fn cubic_per_born(channel: Channel) -> f64 {
    let (beam, g) = beam_parameters(channel);
    (-8. * beam) * (g - 1.5 * BETA0_LIGHT) / 4.
}

fn beam_parameters(channel: Channel) -> (f64, f64) {
    match channel {
        Channel::Qqbar => (CF, 0.),
        Channel::Gg => (CA, -2. * BETA0_LIGHT),
    }
}

/// Integrated one-loop light hard current through ε¹ after minimal IR
/// subtraction. The common timelike scalar is
/// e^(γε) Γ(1+ε)Γ(1−ε)²/Γ(2−2ε) (μ²/(-s-i0))^ε / ε.
/// Its d-dependent multipliers are −2(d−2)/(d−1) in qq and
/// 2(d−4)/[(d−2)(d−1)] in gg, including both quark triangles in gg.
/// These are the same reconstructed dimension weights used by the
/// transport-based LightQuarkCalculator. In gg the scalar multiplies
/// light_quark_current times the colour commutator.
fn light_hard(channel: Channel, s: f64, mu2: f64) -> [C64; 2] {
    let l = C64::new(mu2.ln() - s.ln(), PI);
    match channel {
        Channel::Qqbar => {
            let t = l + 5. / 3.;
            [
                t * BETA0_LIGHT,
                (t * t * 0.5 + (31. / 18. - PI * PI / 12.)) * BETA0_LIGHT,
            ]
        }
        Channel::Gg => [
            C64::new(-2. * TF / 3., 0.),
            (l + 11. / 3.) * (-2. * TF / 3.),
        ],
    }
}

/// All projections below, except born, carry the factor two in 2⟨M⁰|…⟩.
struct Overlaps {
    born: f64,
    gamma0_born: C64,
    light_hard: [C64; 2],
    gamma0_light_hard: C64,
}

fn gluon_overlaps(gamma: &PoleOperator, [a, b]: [C64; 2], j: C64, hard: [C64; 2]) -> Overlaps {
    let tree = [a, b, ZERO];
    let project = |v| colour_inner_product(&tree, &GG_COLOUR_GRAM, &v) * 2.;
    let gamma0 = |v| gamma.gg(v).single.map(|w| w * (2. * REMOVE_LOOP_FACTOR));
    let overlap = project([j, -j, ZERO]);
    Overlaps {
        born: project(tree).re * 0.5,
        gamma0_born: project(gamma0([a, b])),
        light_hard: hard.map(|w| overlap * w),
        gamma0_light_hard: project(gamma0([j, -j])) * hard[0],
    }
}

fn poles(channel: Channel, p: Overlaps, hard: Option<C64>) -> LightPoleInterference {
    let (beam, g) = beam_parameters(channel);
    let twice_born = 2. * p.born;
    let gamma1_prime = -2. * beam * CUSP1_LIGHT;
    let double = p.gamma0_born * ((g - BETA0_LIGHT) / 4.)
        + twice_born * (gamma1_prime / 16. - BETA0_PURE * g / 4.)
        - p.light_hard[0] * (2. * beam);
    let (beam_gamma0, beam_gamma1_light) = match channel {
        Channel::Qqbar => (-3. * CF, CF * TF * (130. / 27. + 2. * PI * PI / 3.)),
        Channel::Gg => (
            -BETA0_PURE,
            TF * (CA * (256. / 27. - 2. * PI * PI / 9.) + 4. * CF),
        ),
    };
    let noncusp0 = 2. * (beam_gamma0 - 2. * CF);
    let noncusp1_light = 2. * (beam_gamma1_light + 40. * CF * TF / 9.);
    let gamma1_light =
        (p.gamma0_born - noncusp0 * twice_born) * (CUSP1_LIGHT / 4.) + noncusp1_light * twice_born;
    let single = gamma1_light * 0.25 - p.light_hard[1] * (2. * beam) + p.gamma0_light_hard * 0.5;
    LightPoleInterference {
        born: p.born,
        higher_poles: [ZERO, C64::new(p.born * cubic_per_born(channel), 0.), double],
        single_without_gluon_hard: single,
        gluon_hard_weight: g / 2.,
        single: if g == 0. {
            Some(single)
        } else {
            hard.map(|v| single + v * (g / 2.))
        },
    }
}

fn sum_rows(rows: &[LightPoleHelicity; 16]) -> LightPoleInterference {
    let all = || rows.iter().map(|r| &r.interference);
    let single = all().try_fold(ZERO, |a, r| Some(a + r.single?));
    LightPoleInterference {
        born: all().map(|r| r.born).sum(),
        higher_poles: array::from_fn(|i| all().fold(ZERO, |a, r| a + r.higher_poles[i])),
        single_without_gluon_hard: all().fold(ZERO, |a, r| a + r.single_without_gluon_hard),
        gluon_hard_weight: rows[0].interference.gluon_hard_weight,
        single,
    }
}

/// Native signed poles with the coupling and flavour multiplicity stripped.
/// Multiply the returned Laurent coefficients by five for five light quarks.
/// This is the virtual Born–two-loop interference; the one-loop square is
/// a separate contribution to the NNLO cross section.
pub fn light_poles(
    channel: Channel,
    point: &PhaseSpacePoint,
    mu_squared: f64,
    gluon_hard: Option<&GluonHardInput>,
) -> Result<TwoLoopLightPoles, String> {
    let gamma = PoleOperator::new(point, mu_squared, 0)?;
    if let Some(hard) = gluon_hard {
        if channel != Channel::Gg
            || !hard
                .helicities
                .iter()
                .all(|z| z.re.is_finite() && z.im.is_finite())
        {
            return Err(
                "a gluon hard input requires the gg channel and 16 finite complex projections"
                    .into(),
            );
        }
    }
    let (helicities, cdr_double_shift, cdr_single_shift) = match channel {
        Channel::Qqbar => {
            let born = QqBorn::from_point(point)?;
            let hard = light_hard(channel, born.s_hat, mu_squared);
            let rows = born.helicities.map(|h| {
                let g = gamma.qqbar(h.amplitude).single_interference * (2. * REMOVE_LOOP_FACTOR);
                LightPoleHelicity {
                    helicities: h.helicities,
                    interference: poles(
                        channel,
                        Overlaps {
                            born: h.colour_sum,
                            gamma0_born: g,
                            light_hard: hard.map(|v| v * (2. * h.colour_sum)),
                            gamma0_light_hard: g * hard[0],
                        },
                        None,
                    ),
                }
            });
            let g = gamma.qqbar(C64::new(1., 0.)).single_interference * (2. * REMOVE_LOOP_FACTOR);
            // A unit octet has squared colour norm 2. Its Lorentz part is
            // identical for the whole qq Born and the light vacuum polarization.
            let unit = poles(
                channel,
                Overlaps {
                    born: 2.,
                    gamma0_born: g,
                    light_hard: hard.map(|w| w * 4.),
                    gamma0_light_hard: g * hard[0],
                },
                None,
            );
            let ratio = born.cdr_spin_colour_sum_eps / unit.born;
            (
                rows,
                unit.higher_poles[1] * ratio,
                unit.higher_poles[2] * ratio,
            )
        }
        Channel::Gg => {
            let born = GgBorn::from_point(point)?;
            let hard = light_hard(channel, born.s_hat, mu_squared);
            let rows = array::from_fn(|i| {
                let h = &born.helicities[i];
                LightPoleHelicity {
                    helicities: h.helicities,
                    interference: poles(
                        channel,
                        gluon_overlaps(&gamma, h.amplitudes, h.light_quark_current, hard),
                        gluon_hard.map(|input| input.helicities[i]),
                    ),
                }
            });
            let (mut double, mut single) = (ZERO, ZERO);
            for state in evanescent_spin_states(point)? {
                let sum = poles(
                    channel,
                    gluon_overlaps(&gamma, state.amplitudes, state.light_current, hard),
                    None,
                );
                double += sum.higher_poles[1] * state.weights[0];
                single +=
                    sum.higher_poles[2] * state.weights[0] + sum.higher_poles[1] * state.weights[1];
            }
            (rows, double, single)
        }
    };
    let hv_spin_sum = sum_rows(&helicities);
    let mut cdr_spin_sum = hv_spin_sum.clone();
    cdr_spin_sum.higher_poles[2] += cdr_double_shift;
    cdr_spin_sum.single_without_gluon_hard += cdr_single_shift;
    cdr_spin_sum.single = hv_spin_sum.single.map(|v| v + cdr_single_shift);
    Ok(TwoLoopLightPoles {
        channel,
        mu_squared,
        physical_light_flavours: 5,
        closed_top_in_gluon_hard: gluon_hard.map(|h| h.include_closed_top),
        helicities,
        hv_spin_sum,
        cdr_spin_sum,
    })
}
