//! Infrared poles of the UV-renormalized two-loop tt̄H amplitude linear in
//! the number of massless Dirac flavours. The expansion parameter is
//! a=αs/(4π). Results are coefficients of a² with the unit-coupling Born
//! normalization, i.e. 2⟨M⁰|M²⟩, summed over colours without an initial
//! average. Multiply by (16π²)⁻² for the native g_s=|Htt|=1 loop convention.
//! Like the Born, interferences have units of inverse mass squared.
//!
//! The top mass, Yukawa and residue are on shell. The coupling is αs^(5)(μ)
//! in MS-bar with the massive top subtracted at zero momentum at any supplied
//! scale μ². Light multiplicity scales the selected polynomial coefficient.
//! The pure-pole colour operator M=ZH has physical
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

pub mod full_gluon;
#[cfg(test)]
mod tests;
mod uv;
pub use uv::{LightUvCounterterms, LightUvInsertions, MixedUvCounterterms};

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
    include_closed_top: bool,
    helicities: [C64; 16],
    mu_squared: f64,
    top_mass: f64,
    point: crate::kinematics::Invariants,
}

impl GluonHardInput {
    pub fn new(
        point: &PhaseSpacePoint,
        mu_squared: f64,
        include_closed_top: bool,
        helicities: [C64; 16],
    ) -> Result<Self, String> {
        if !mu_squared.is_finite()
            || mu_squared <= 0.
            || !helicities
                .iter()
                .all(|z| z.re.is_finite() && z.im.is_finite())
        {
            return Err(
                "a gg hard input needs positive μ² and 16 finite signed projections".into(),
            );
        }
        Ok(Self {
            include_closed_top,
            helicities,
            mu_squared,
            top_mass: point.top_mass(),
            point: point.invariants(),
        })
    }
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
            || full.coupling_scheme != crate::calculator::FULL_VIRTUAL_COUPLING_SCHEME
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
        let mut rows = [([0; 4], 0., ZERO); 16];
        for (row, h) in rows.iter_mut().zip(&m.helicities) {
            *row = (
                h.helicities,
                h.born,
                *h.hard_interference
                    .get(finite)
                    .ok_or("incomplete one-loop finite helicity")?,
            );
        }
        Self::from_five_flavour_finite(point, m.mu_squared, rows)
    }

    /// Convert saved finite native gg rows to the zero-light hard input.
    /// Each tuple is (helicity, Born norm, finite signed 2⟨M⁰|H¹⟩),
    /// in native unit couplings including 1/(16π²), the MS-bar loop measure,
    /// five light flavours and one decoupled top. Rows follow GgBorn order.
    pub fn from_five_flavour_finite(
        point: &PhaseSpacePoint,
        mu_squared: f64,
        rows: [([i8; 4], f64, C64); 16],
    ) -> Result<Self, String> {
        let born = GgBorn::from_point(point)?;
        let w = light_hard(Channel::Gg, born.s_hat, mu_squared)[0];
        let mut helicities = [ZERO; 16];
        for ((h, (label, norm, finite)), out) in
            born.helicities.iter().zip(rows).zip(&mut helicities)
        {
            if label != h.helicities
                || !norm.is_finite()
                || (norm - h.colour_sum).abs()
                    > 128. * f64::EPSILON * h.colour_sum.max(f64::MIN_POSITIVE)
            {
                return Err(
                    "one-loop hard input and two-loop Born helicities or masses differ".into(),
                );
            }
            let [a, b] = h.amplitudes;
            let j = h.light_quark_current;
            let overlap = colour_inner_product(&[a, b, ZERO], &GG_COLOUR_GRAM, &[j, -j, ZERO]) * 2.;
            *out = finite * REMOVE_LOOP_FACTOR - overlap * w * 5.;
        }
        Self::new(point, mu_squared, true, helicities)
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct LightPoleInterference {
    pub born: f64,
    /// Powers −4, −3, −2 at the reported light multiplicity.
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
    pub top_mass: f64,
    pub higgs_mass: f64,
    pub invariants: crate::kinematics::Invariants,
    pub light_flavours: u32,
    pub complete_through_epsilon_power: i32,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub required_for_single_pole: Option<&'static str>,
    pub normalization: &'static str,
    pub scheme: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub native_one_loop_source: Option<HardSourceDiagnostics>,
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

#[derive(Serialize)]
pub struct HardSourceDiagnostics {
    pub scalar_source: String,
    pub master_verified_digits: u32,
    pub one_loop_numerator_holdout_max_scaled_error: f64,
    /// Finite one-loop master and contraction-roundoff errors after
    /// propagation to the two-loop single pole, in its reported normalization.
    pub single_master_abs_error: [f64; 16],
    pub single_projection_roundoff_estimate: [f64; 16],
    pub single_spin_sum_master_abs_error: f64,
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

#[derive(Serialize)]
pub struct QuarkFiniteSubtraction {
    /// Signed complex 2⟨M⁰|[Z₂M⁰+Z₁H¹]_{ε⁰}⟩ at each HV helicity.
    pub helicities: [C64; 16],
    pub hv_spin_sum: C64,
    pub cdr_spin_sum: C64,
}

/// Finite part to subtract from a UV-renormalized qq two-loop light
/// interference to obtain the minimal-IR hard remainder. The zero-light
/// one-loop coefficient drops out of this channel. The light–heavy mixed
/// monomial has no qq IR subtraction in the decoupled coupling. The UV
/// finite amplitude must be supplied separately.
pub fn qqbar_finite_subtraction(
    point: &PhaseSpacePoint,
    mu_squared: f64,
    n_light: u32,
) -> Result<QuarkFiniteSubtraction, String> {
    let gamma = PoleOperator::new(point, mu_squared, 0)?;
    let born = QqBorn::from_point(point)?;
    let t = C64::new(mu_squared.ln() - born.s_hat.ln() + 5. / 3., PI);
    let log2 = 31. / 18. - PI * PI / 12.;
    let zeta3 = 1.202_056_903_159_594_2;
    // Logarithm of the same massless-quark bubble times its rational
    // d-dimensional numerator, through ε³ after extracting the simple pole.
    let log3 = 197. / 81. - 7. * zeta3 / 3.;
    let hard2 = (t * t * t / 6. + t * log2 + log3) * BETA0_LIGHT;
    let hard = light_hard(Channel::Qqbar, born.s_hat, mu_squared);
    let single1_per_born =
        gamma.qqbar(C64::new(1., 0.)).single_interference * (REMOVE_LOOP_FACTOR / 2.);
    let hv_per_born = (hard2 * (-4. * CF) + single1_per_born * hard[1]) * f64::from(n_light);
    let helicities = born.helicities.map(|h| hv_per_born * h.colour_sum);
    let hv_spin_sum = hv_per_born * born.spin_colour_sum;
    let per = poles(
        Channel::Qqbar,
        Overlaps {
            born: 1.,
            gamma0_born: single1_per_born * 2.,
            light_hard: hard.map(|v| v * 2.),
            gamma0_light_hard: single1_per_born * 2. * hard[0],
        },
        None,
    );
    let cdr_spin_sum = hv_spin_sum
        + per.single_without_gluon_hard * (born.cdr_spin_colour_sum_eps * f64::from(n_light));
    Ok(QuarkFiniteSubtraction {
        helicities,
        hv_spin_sum,
        cdr_spin_sum,
    })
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
    // At a², M₂ = Z₂ B + Z₁ H₁ + H₂, with pure-pole Z. Write
    // Γ₀ = G + n_l g and β₀ = β_pure + n_l β_light. The light part
    // of Z₂[-2] is (g−β_light)G/4 − β_pure g/4 + Γ₁'_light/16.
    // Z₁[-2] H₁,light[0] supplies the remaining double-pole term.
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
    // All dipoles share γ_cusp,1|light / γ_cusp,0, including β coth β
    // on the heavy pair. The extra two-loop massive and three-leg
    // functions contain only C_A and have zero coefficient here.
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
        let k = point.invariants();
        if channel != Channel::Gg
            || hard.mu_squared != mu_squared
            || hard.top_mass != point.top_mass()
            || hard.point.coordinates() != k.coordinates()
            || hard.point.signed_volume != k.signed_volume
            || hard.point.higgs_mass_squared != k.higgs_mass_squared
        {
            return Err(
                "the gluon hard input must match the gg channel, scale, masses and oriented event"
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
        top_mass: point.top_mass(),
        higgs_mass: point.higgs_mass(),
        invariants: point.invariants(),
        light_flavours: 1,
        complete_through_epsilon_power: if hv_spin_sum.single.is_some() { -1 } else { -2 },
        required_for_single_pole: if hv_spin_sum.single.is_none() {
            Some(
                "zero-light one-loop finite MS-bar hard interference for this gg event and scale; CLI: supply a full-virtual anchor, Python: use FullVirtualCalculator.two_loop_light_poles",
            )
        } else {
            None
        },
        normalization: "2<Born|two-loop>, coefficient of (alpha_s/(4*pi))^2; SU(3) colours summed, no initial average, units of inverse mass squared",
        scheme: "five-flavour alpha_s^(5)(mu) in MS-bar with the massive top decoupled at zero momentum; mu_squared is the actual renormalization scale squared; (4pi)^epsilon exp(-gamma_E epsilon) stripped per loop; on-shell top mass, Yukawa and residues; HV helicities and CDR spin sum; Feynman +i0",
        native_one_loop_source: None,
        physical_light_flavours: 5,
        closed_top_in_gluon_hard: gluon_hard.map(|h| h.include_closed_top),
        helicities,
        hv_spin_sum,
        cdr_spin_sum,
    })
}

/// The signed interference at the requested linear light multiplicity.
/// Set one for the coefficient, five for five light flavours. The Born stays
/// in its original normalization. With zero flavours every coefficient vanishes.
pub fn light_poles_for_flavours(
    channel: Channel,
    point: &PhaseSpacePoint,
    mu_squared: f64,
    n_light: u32,
    hard: Option<&GluonHardInput>,
) -> Result<TwoLoopLightPoles, String> {
    let mut out = light_poles(channel, point, mu_squared, hard)?;
    if n_light != 1 {
        let w = f64::from(n_light);
        for r in out
            .helicities
            .iter_mut()
            .map(|h| &mut h.interference)
            .chain([&mut out.hv_spin_sum, &mut out.cdr_spin_sum])
        {
            r.higher_poles = r.higher_poles.map(|p| p * w);
            r.single_without_gluon_hard *= w;
            r.gluon_hard_weight *= w;
            r.single = if n_light == 0 {
                Some(ZERO)
            } else {
                r.single.map(|p| p * w)
            };
        }
        out.light_flavours = n_light;
        if n_light == 0 {
            out.complete_through_epsilon_power = -1;
            out.required_for_single_pole = None;
        }
    }
    Ok(out)
}

/// Include the finite, zero-light one-top hard input evaluated using a complete
/// native one-loop result. The scalar errors are propagated to the simple pole.
pub fn light_poles_from_full(
    point: &PhaseSpacePoint,
    full: &crate::calculator::FullVirtualResult,
    n_light: u32,
) -> Result<TwoLoopLightPoles, String> {
    let hard = GluonHardInput::from_full_virtual(point, full)?;
    let m = &full.amplitude;
    let mut out = light_poles_for_flavours(Channel::Gg, point, m.mu_squared, n_light, Some(&hard))?;
    let finite = m
        .epsilon_powers
        .iter()
        .position(|&p| p == 0)
        .ok_or("missing one-loop finite coefficient")?;
    let weight = REMOVE_LOOP_FACTOR * out.hv_spin_sum.gluon_hard_weight.abs();
    let mut errors = [0.; 16];
    let mut roundoff = [0.; 16];
    for (i, h) in m.helicities.iter().enumerate() {
        errors[i] = *h
            .master_abs_error
            .get(finite)
            .ok_or("missing one-loop finite uncertainty")?
            * weight;
        roundoff[i] = *h
            .projection_roundoff_estimate
            .get(finite)
            .ok_or("missing one-loop finite roundoff estimate")?
            * weight;
    }
    out.native_one_loop_source = Some(HardSourceDiagnostics {
        scalar_source: m.diagnostics.master_source.clone(),
        master_verified_digits: m.diagnostics.master_verified_digits,
        one_loop_numerator_holdout_max_scaled_error: m
            .diagnostics
            .numerator_holdout_max_scaled_error,
        single_master_abs_error: errors,
        single_spin_sum_master_abs_error: errors.iter().sum(),
        single_projection_roundoff_estimate: roundoff,
    });
    Ok(out)
}
