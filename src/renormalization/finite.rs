//! Colour-vector ultraviolet renormalization and minimal infrared subtraction.

use super::{
    InfraredPoles, LOOP_FACTOR, PoleOperator, TopCoupling, UvCounterterms, ZERO, ZETA_3, beta_0,
};
use crate::amplitude::{
    BornHelicity, C64, GG_COLOUR_GRAM, GgBornHelicity, QQBAR_COLOUR_GRAM, QqBorn,
    colour_inner_product,
};
use crate::{families::Channel, kinematics::PhaseSpacePoint};
use serde::Serialize;
use std::{array, f64::consts::PI};

/// The four-dimensional, unaveraged HV spin state is fixed. All arrays start
/// at ε⁻² and end at ε². Pole slots of the hard remainder contain numerical
/// residuals, so they can be used to verify the supplied bare vector.
#[derive(Serialize)]
#[serde(bound(serialize = "[C64; N]: Serialize"))]
pub struct VirtualProjection<const N: usize> {
    pub renormalized_amplitude: [[C64; N]; 5],
    pub hard_amplitude: [[C64; N]; 5],
    pub bare_interference: [C64; 5],
    pub renormalized_interference: [C64; 5],
    pub hard_interference: [C64; 5],
}

/// Prepared one-loop subtraction at fixed point, scale, and top decoupling.
/// The supplied bare loops must use e^(γ_E ε) in the native scalar measure,
/// include the μ² scale and 1/(16π²), and retain the full colour vector.
pub struct VirtualProjector {
    pub infrared: PoleOperator,
    quark_uv: UvCounterterms,
    gluon_uv: UvCounterterms,
}

impl VirtualProjector {
    pub fn new(
        point: &PhaseSpacePoint,
        mu_squared: f64,
        n_light: u32,
        coupling: TopCoupling,
    ) -> Result<Self, String> {
        let uv = |c| UvCounterterms::new(c, point.top_mass(), mu_squared, n_light, coupling);
        Ok(Self {
            infrared: PoleOperator::new(point, mu_squared, n_light)?,
            quark_uv: uv(Channel::Qqbar)?,
            gluon_uv: uv(Channel::Gg)?,
        })
    }

    /// Bare basis (octet, singlet).
    pub fn qqbar(&self, tree: &BornHelicity, bare: &[[C64; 2]; 5]) -> VirtualProjection<2> {
        finish(
            bare,
            [tree.amplitude, ZERO],
            [tree.internal_mass_insertion, ZERO],
            &QQBAR_COLOUR_GRAM,
            self.infrared.qqbar(tree.amplitude),
            &self.quark_uv,
        )
    }

    /// Bare basis (T^a T^b, T^b T^a, δ^ab 1).
    pub fn gg(&self, tree: &GgBornHelicity, bare: &[[C64; 3]; 5]) -> VirtualProjection<3> {
        let [a, b] = tree.amplitudes;
        let [da, db] = tree.internal_mass_insertion;
        finish(
            bare,
            [a, b, ZERO],
            [da, db, ZERO],
            &GG_COLOUR_GRAM,
            self.infrared.gg([a, b]),
            &self.gluon_uv,
        )
    }

    /// Convert a full, spin/colour-summed bare qqbar HV interference to CDR
    /// in the native MS-bar loop measure. A mass insertion has its own
    /// evanescent spin projection and contributes to the finite term.
    pub fn qqbar_bare_hv_to_cdr(&self, hv: [C64; 3], born: &QqBorn) -> [C64; 3] {
        let eps = born.cdr_spin_colour_sum_eps;
        let mut cdr = self.infrared.qqbar_hv_to_cdr(hv, eps);
        cdr[2].re -= 2.
            * (self.quark_uv.born[1] * eps
                + self.quark_uv.mass_insertion[1] * born.cdr_mass_interference_eps);
        cdr
    }
}

fn finish<const N: usize>(
    bare: &[[C64; N]; 5],
    born: [C64; N],
    dm: [C64; N],
    gram: &[[f64; N]; N],
    ir: InfraredPoles<N>,
    uv: &UvCounterterms,
) -> VirtualProjection<N> {
    let ren = uv.renormalize(bare, &born, &dm);
    // The one-loop MS-bar IR operator contains pure poles. The HV Born
    // colour vector has no positive powers of ε. Subtract before contraction.
    let mut hard = ren;
    for c in 0..N {
        hard[0][c] -= ir.double[c];
        hard[1][c] -= ir.single[c];
    }
    let project =
        |series: &[[C64; N]; 5]| series.map(|v| colour_inner_product(&born, gram, &v) * 2.);
    VirtualProjection {
        renormalized_amplitude: ren,
        hard_amplitude: hard,
        bare_interference: project(bare),
        renormalized_interference: project(&ren),
        hard_interference: project(&hard),
    }
}

impl PoleOperator {
    /// Full unaveraged qqbar spin sum, from native renormalized HV to CDR
    /// through ε⁰. The input is 2⟨M0|M1⟩ in the MS-bar loop measure and
    /// born_eps is the coefficient of ε in the CDR Born square. Eq. (37)
    /// of Agarwal et al.; the qqbar CDR Born is exactly linear in ε.
    pub fn qqbar_hv_to_cdr(&self, mut hv: [C64; 3], born_eps: f64) -> [C64; 3] {
        let unit = self.qqbar(C64::new(1., 0.));
        hv[1] += unit.double_interference * (born_eps / QQBAR_COLOUR_GRAM[0][0]);
        hv[2] += unit.single_interference * (born_eps / QQBAR_COLOUR_GRAM[0][0]);
        hv
    }

    /// Remove the colour-space IR operator from a full *CDR* spin sum
    /// through ε⁰. Both ε⁻² B_ε and ε⁻¹ B_ε have observable effects.
    pub fn qqbar_cdr_hard(&self, mut cdr: [C64; 3], born: &QqBorn) -> [C64; 3] {
        let unit = self.qqbar(C64::new(1., 0.));
        let double = unit.double_interference / QQBAR_COLOUR_GRAM[0][0];
        let single = unit.single_interference / QQBAR_COLOUR_GRAM[0][0];
        let b0 = born.spin_colour_sum;
        let b1 = born.cdr_spin_colour_sum_eps;
        cdr[0] -= double * b0;
        cdr[1] -= single * b0 + double * b1;
        cdr[2] -= single * b1;
        cdr
    }
}

/// Convert the three coefficients supplied by MadLoop (double, single,
/// finite) to the native MS-bar measure. This holds for bare and renormalized
/// amplitudes. The ratio of prefactors is 1−π² ε²/12 at this depth.
pub fn madloop_to_msbar(mut mg: [C64; 3]) -> [C64; 3] {
    mg[2] -= mg[0] * (PI * PI / 12.);
    mg
}

/// Full gg UV-renormalized interference in the Cε=(4π)^ε Γ(1+ε)
/// normalization of Buccioni et al., at μ=m_t. Takes a native HV spin sum
/// or a single helicity in decoupled αs(n_light), and its colour-summed Born.
/// Couplings and incoming-state averages remain the caller's responsibility.
/// Besides the bare measure, Eq. (4.2) defines αs using Cε; the difference
/// in its pure-pole counterterm first contributes at ε¹.
/// The scale check admits only binary64 roundoff in the published parameters
/// (16 machine epsilons relative in μ²), including their ancillary mass input.
pub fn gluon_publication(
    native: [C64; 5],
    born: f64,
    n_light: u32,
    mu_squared: f64,
    top_mass: f64,
) -> Result<[C64; 5], String> {
    let mt_squared = top_mass * top_mass;
    if !mu_squared.is_finite()
        || mu_squared <= 0.0
        || !mt_squared.is_finite()
        || mt_squared <= 0.0
        || top_mass <= 0.0
        || (mu_squared - mt_squared).abs() > 16.0 * f64::EPSILON * mt_squared.max(mu_squared)
    {
        return Err(
            "the Buccioni publication conversion requires μ = mt (positive finite μ² and mt)"
                .into(),
        );
    }
    let zeta2 = PI * PI / 6.;
    let zeta4 = PI.powi(4) / 90.;
    // R = exp(−γ_E ε)/Γ(1+ε).
    let r = [
        1.,
        0.,
        -zeta2 / 2.,
        ZETA_3 / 3.,
        -zeta4 / 4. + zeta2.powi(2) / 8.,
    ];
    let mut paper = array::from_fn(|k| (0..=k).fold(ZERO, |x, i| x + native[k - i] * r[i]));
    // In native decoupled gg, heavy coupling and external gluon residues
    // cancel. In the paper's active scheme their sum is also −β0(n_l)/ε.
    // Restore that pure pole after multiplying the renormalized series by R.
    let shift = 2. * LOOP_FACTOR * born * beta_0(n_light);
    paper[3].re += shift * r[2];
    paper[4].re += shift * r[3];
    Ok(paper)
}
