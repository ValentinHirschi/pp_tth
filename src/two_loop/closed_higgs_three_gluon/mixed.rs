//! Signed fixed-helicity commutator for the 38 mixed closed-Higgs diagrams.
use super::{ClosedHiggsParents, MixedSewing, virtualities};
use crate::{
    amplitude::{C64, GG_COLOUR_GRAM, GgBorn, GgBornHelicity, colour_inner_product},
    contraction::{MasterProjection, RawAmplitude},
    families::ScalarSector,
    kinematics::PhaseSpacePoint,
    master_bank::BankPoint,
    virtual_amplitude::{check_scalar_point, project_supplied},
};
use serde::Serialize;
use std::{array, f64::consts::PI};
use symbolica_amflow::LaurentExpansion;

pub(super) const ZERO: C64 = C64::new(0., 0.);
pub(super) fn norm(z: C64) -> f64 {
    z.re.hypot(z.im)
}
pub(super) fn octet(v: [C64; 3]) -> C64 {
    (v[0] - v[1]) * 0.5
}
const EULER: f64 = 0.577_215_664_901_532_9;
const FIRST: i32 = -3;
/// One massless flavour with T_F=1/2, g_s=g_Htt=1.
pub const LIGHT_POLE: f64 = -0.5 / (12. * PI * PI);

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum MixedDepth {
    /// One-loop finite, two-loop simple poles and the minimally subtracted hard finite.
    HardFinite,
    /// Also the one-loop epsilon coefficient and the bare and UV-renormalized two-loop finite.
    AllFinite,
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct ClosedHiggsHelicity {
    pub helicities: [i8; 4],
    pub one_loop_finite: C64,
    pub one_loop_epsilon_one: Option<C64>,
    pub bare_single: C64,
    pub bare_finite: Option<C64>,
    pub renormalized_single: C64,
    pub renormalized_finite: Option<C64>,
    pub hard_finite: C64,
}

impl ClosedHiggsHelicity {
    /// Convert the commutator coefficient to the signed, unaveraged
    /// 2<Born|[T^a,T^b] A_-> SU(3) colour interference in GeV^-2.
    pub fn signed_interference(&self, born: &GgBornHelicity) -> Result<Self, String> {
        if self.helicities != born.helicities {
            return Err("different Born and loop helicities".into());
        }
        let [a, b] = born.amplitudes;
        let one = C64::new(1., 0.);
        let k = colour_inner_product(&[a, b, ZERO], &GG_COLOUR_GRAM, &[one, -one, ZERO]) * 2.;
        let mul = |v: C64| k * v;
        Ok(Self {
            helicities: self.helicities,
            one_loop_finite: mul(self.one_loop_finite),
            one_loop_epsilon_one: self.one_loop_epsilon_one.map(mul),
            bare_single: mul(self.bare_single),
            bare_finite: self.bare_finite.map(mul),
            renormalized_single: mul(self.renormalized_single),
            renormalized_finite: self.renormalized_finite.map(mul),
            hard_finite: mul(self.hard_finite),
        })
    }
}

#[derive(Debug, Serialize)]
pub struct ClosedHiggsMixed {
    /// Coefficients of [T^a,T^b] in GeV^-1.
    pub helicities: [ClosedHiggsHelicity; 16],
    /// Highest raw scalar Laurent power actually required, by frozen column.
    pub required_scalar_powers: Vec<Option<i32>>,
    pub mu_squared: f64,
    pub maximum_numerator_holdout: f64,
    /// Absolute massive-scalar measurement errors propagated to each helicity.
    pub scalar_errors: [ClosedHiggsScalarErrors; 16],
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct ClosedHiggsScalarErrors {
    pub one_loop_finite: f64,
    pub one_loop_epsilon_one: Option<f64>,
    pub bare_or_renormalized_single: f64,
    pub bare_or_renormalized_finite: Option<f64>,
    pub hard_finite: f64,
}

/// Contract one native massive parent at the specified scale. The caller supplies
/// raw dimensionless scalar masters in the d^Dk/(i*pi^(D/2)) normalization.
/// The exponential restores the MS-bar measure with its physical renormalization scale.
pub fn massive_series(
    projection: &MasterProjection<'_>,
    scalars: &[LaurentExpansion],
    mt: f64,
    mu_squared: f64,
    last: i32,
) -> Result<RawAmplitude, String> {
    if !(0..=1).contains(&last)
        || projection.first_weight_power().unwrap_or(0) - 2 < FIRST
        || !mt.is_finite()
        || mt <= 0.
        || !mu_squared.is_finite()
        || mu_squared <= 0.
    {
        return Err("invalid massive parent order, scale or scalar weight valuation".into());
    }
    let l = EULER + (mu_squared / (mt * mt)).ln();
    let mut scale = vec![-1. / (16. * PI * PI * mt)];
    for n in 1..=(last - FIRST) as usize {
        scale.push(scale[n - 1] * l / n as f64);
    }
    project_supplied(
        projection,
        &projection.masters,
        scalars,
        "closed-top Higgs scalar source",
        FIRST,
        last,
        &scale,
    )
    .map(|(raw, _)| raw)
}

impl ClosedHiggsParents {
    /// Evaluate the antisymmetric part of all 38 closed-Higgs mixed diagrams,
    /// per light flavour, in HV with a decoupled top, MS-bar coupling and minimal IR subtraction.
    /// Supply one raw scalar Laurent expansion for every ordered master. Values
    /// and their absolute errors are required only where native weights consume them.
    /// HardFinite consequently needs no positive massive triangle or box orders.
    pub fn evaluate_mixed(
        &self,
        point: &PhaseSpacePoint,
        at: &BankPoint,
        keys: &[ScalarSector],
        scalars: &[LaurentExpansion],
        mu_squared: f64,
        depth: MixedDepth,
    ) -> Result<ClosedHiggsMixed, String> {
        check_scalar_point(point, at)?;
        if !mu_squared.is_finite() || mu_squared <= 0. {
            return Err("expected a positive finite renormalization scale squared".into());
        }
        let last = if depth == MixedDepth::AllFinite { 1 } else { 0 };
        let born = GgBorn::from_point(point)?;
        let sew = MixedSewing::new(&born, None)?;
        let mt = point.top_mass();
        let log_scale = (mu_squared / (mt * mt)).ln();
        let beams = super::axial_polarizations(point)?;
        let finite_bubbles = virtualities(&born)
            .map(|x| C64::new(5. / 3. - x.abs().ln(), if x > 0. { PI } else { 0. }) * LIGHT_POLE);
        let mut heavy = [ZERO; 16];
        let mut derivative = [ZERO; 16];
        let mut hard = [ZERO; 16];
        let mut heavy_error = [0.; 16];
        let mut derivative_error = [0.; 16];
        let mut hard_error = [0.; 16];
        let mut required = vec![None; keys.len()];
        let mut maximum_numerator_holdout = 0_f64;
        for &class in self.groups().keys() {
            let matrix = self.project_with_polarizations(class, point, keys, last + 2, beams)?;
            for (j, r) in required.iter_mut().enumerate() {
                if let Some(first) = matrix.first_power_for_master(j) {
                    *r = Some(r.unwrap_or(i32::MIN).max(last - first));
                }
            }
            // A failed dimensional holdout invalidates every external-state current.
            let check = matrix.numerator_accuracy(1e-8)?;
            if !check.meets_requested_tolerance {
                return Err(format!(
                    "closed-Higgs numerator holdout in {class:?}: {check:?}"
                ));
            }
            maximum_numerator_holdout = maximum_numerator_holdout.max(check.worst_target_residual);
            let raw = massive_series(&matrix, scalars, mt, mu_squared, last)?;
            let leading = &raw.coefficients[(-FIRST) as usize];
            let finite = sew.hard_parent(class, leading, &finite_bubbles)?;
            let project_error = |power: i32| {
                raw.scalar_abs_error[(power - FIRST) as usize].map(|e| (e[0] + e[1]) / 2.)
            };
            let e0 = project_error(0);
            let e1 = (last == 1).then(|| project_error(1));
            let eh = sew.hard_parent_error(class, e0, &finite_bubbles)?;
            for h in 0..16 {
                heavy[h] += octet(leading[h]);
                hard[h] += octet(finite[h]);
                heavy_error[h] += e0[h];
                hard_error[h] += eh[h];
                if last == 1 {
                    derivative[h] += octet(raw.coefficients[(1 - FIRST) as usize][h]);
                    derivative_error[h] += e1.as_ref().unwrap()[h];
                }
            }
        }
        let helicities = array::from_fn(|h| {
            let h0 = heavy[h];
            let h1 = (last == 1).then_some(derivative[h]);
            // Both vacuum insertions have residue P and the proper vertex has
            // residue -P times its tree. Net scale variation is P ln(mu²/mt²)
            // on every massive parent after the minimal hard subtraction.
            let finite = hard[h] + h0 * (LIGHT_POLE * log_scale);
            let pole = h0 * LIGHT_POLE;
            ClosedHiggsHelicity {
                helicities: born.helicities[h].helicities,
                one_loop_finite: h0,
                one_loop_epsilon_one: h1,
                bare_single: pole,
                bare_finite: h1.map(|v| finite + v * LIGHT_POLE),
                renormalized_single: -pole,
                renormalized_finite: h1.map(|v| finite - v * LIGHT_POLE),
                hard_finite: finite,
            }
        });
        Ok(ClosedHiggsMixed {
            helicities,
            required_scalar_powers: required,
            mu_squared,
            maximum_numerator_holdout,
            scalar_errors: array::from_fn(|h| {
                let e0 = heavy_error[h];
                let e1 = (last == 1).then_some(derivative_error[h]);
                let hard_finite = hard_error[h] + (LIGHT_POLE * log_scale).abs() * e0;
                ClosedHiggsScalarErrors {
                    one_loop_finite: e0,
                    one_loop_epsilon_one: e1,
                    bare_or_renormalized_single: e0 * LIGHT_POLE.abs(),
                    bare_or_renormalized_finite: e1.map(|e| hard_finite + LIGHT_POLE.abs() * e),
                    hard_finite,
                }
            }),
        })
    }
}
