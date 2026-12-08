//! Two-loop closed-top contribution to the on-shell gluon residue for gg.
//!
//! This is the one constant the two-loop UV map in [`super::two_loop`] leaves
//! open for gg: the n_h part of the external-residue factor
//! Z_ext = (√Z₃)² = Z₃ at relative order a², with C_F T_F and C_A T_F terms.
//!
//! # Source and normalization
//!
//! Czakon, Mitov, Moch, arXiv:0707.4139, eq. (22) (reproduced in Bärnreuther,
//! Czakon, Fiedler, arXiv:1312.6279, App. A) give the bare residue with the
//! pole mass:
//!
//!   Z₃ = 1 + a_s^b n_h T_F (−2/(3ε)) + (a_s^b)² n_h T_F [C_F R_F(ε) + C_A R_A(ε)] + n_h² …,
//!   a_s^b = (α_s^b/2π) (μ²/m²)^ε e^{εγ_E} Γ(1+ε),            (eq. 23, S_ε = 1)
//!
//!   R_F = (4ε³ − 7ε − 1) / (ε (4ε³ − 8ε² − ε + 2)),
//!   R_A = (−4ε⁵ + 15ε³ + ε² − 11ε − 3) / (2ε² (4ε⁴ − 4ε³ − 13ε² + 7ε + 6)).
//!
//! With a₀ = α_s^b/(4π) and A = e^{γ_E ε} Γ(1+ε) (μ²/m²)^ε (the release's
//! `on_shell_factor`), a_s^b = 2 a₀ A. Hence the bare two-loop heavy part is
//! 4 a₀² A² T_F (C_F R_F + C_A R_A), and the one-loop part is −a₀ z_h with
//! z_h = (4/3) T_F A/ε, which is the release's one-loop slot.
//!
//! The same rational functions were derived independently from Feynman rules
//! (zero-momentum Taylor expansion of the two-loop self-energy with one top
//! loop, reduced exactly to (m, m, 0) vacuum integrals in general covariant
//! gauge). The derivation matches through ε⁷, has no ξ dependence, and needs
//! the on-shell mass counterterm δ¹ m∂_m Π₁ inside C_F R_F. See
//! `benchmarks/renormalization/closed_top_gluon_residue_derivation.py` and
//! `benchmarks/renormalization/closed-top-gluon-residue.md`.
//!
//! # Mapping to the counterterm operator
//!
//! [`super::two_loop::TwoLoopUvScheme::with_colour`] wires
//! [`ClosedTopGluonResidue::slot`] into its gg n_h external two-loop slot,
//! from ε⁻² through ε⁴, for any colour factors, top mass and scale.
//!
//! [`super::two_loop::TwoLoopUvScheme`] writes M = a₀ y₀ [B + a₀ M¹ + a₀² M²]
//! times Z_ext Z_Q, with a₀ = a Z_a and αs^(n_l) decoupled at zero momentum.
//! Its two-loop external slot at monomial n_h is the a² n_h coefficient of
//! Z₃(a₀(a)). With Z_a = 1 + a (z₀ + z_l + z_h), where z₀ = −β₀^{pure}/ε,
//! this is
//!
//!   Z₃^(2)|_{n_h} = 4 A² T_F (C_F R_F + C_A R_A) − z₀ z_h,
//!
//! The release already carries the n_l n_h slot (−z_l z_h) and the n_h² slot,
//! which is 0 because z_h² − z_h² cancels. Two-loop 1PI terms enter in a₀
//! and cannot tell α^(n_l) from α^(n_l+1), so the slot is the same in either
//! coupling scheme. The external leg count is in Z_ext = Z₃: one √Z₃ for
//! each of the two incoming gluons.
use super::two_loop::{ColourFactors, Laurent};
use crate::amplitude::C64;
use std::f64::consts::PI;

const ZETA: [f64; 9] = [
    0.,
    0.,
    PI * PI / 6.,
    1.202_056_903_159_594_2,
    PI * PI * PI * PI / 90.,
    1.036_927_755_143_369_9,
    PI * PI * PI * PI * PI * PI / 945.,
    1.008_349_277_381_922_8,
    1.004_077_356_197_944_3,
];

/// Coefficients of the rational functions of arXiv:0707.4139 eq. (22), as
/// (numerator ascending in ε, ε-power of the prefactor, denominator ascending).
pub const CMM_EQ22_CF: ([f64; 4], i32, [f64; 4]) = ([-1., -7., 0., 4.], -1, [2., -1., -8., 4.]);
pub const CMM_EQ22_CA: ([f64; 6], i32, [f64; 5]) = ([-3., -11., 1., 15., 0., -4.], -2, [12., 14., -26., -8., 8.]);

/// Laurent coefficients of ε^shift · N(ε)/D(ε) from ε^shift through ε^last.
fn rational_series(num: &[f64], shift: i32, den: &[f64], last: i32) -> Vec<f64> {
    let n = (last - shift + 1).max(0) as usize;
    let mut out = vec![0.; n];
    for k in 0..n {
        let mut v = num.get(k).copied().unwrap_or(0.);
        for j in 1..=k.min(den.len() - 1) {
            v -= den[j] * out[k - j];
        }
        out[k] = v / den[0];
    }
    out
}

/// A = e^{γ_E ε} Γ(1+ε) (μ²/m²)^ε through ε^last (last ≤ 8), l = ln(μ²/m²).
pub fn on_shell_factor_series(l: f64, last: usize) -> Result<Vec<f64>, String> {
    if last > 8 || !l.is_finite() {
        return Err("A is tabulated through ε⁸ for finite ln(μ²/m²)".into());
    }
    // ln A = l ε + Σ_{k≥2} (−1)^k ζ_k ε^k / k
    let log: Vec<f64> = (0..=last)
        .map(|k| match k {
            0 => 0.,
            1 => l,
            _ => (if k % 2 == 0 { 1. } else { -1. }) * ZETA[k] / k as f64,
        })
        .collect();
    let mut out = vec![0.; last + 1];
    out[0] = 1.;
    for k in 1..=last {
        out[k] = (1..=k).map(|j| j as f64 * log[j] * out[k - j]).sum::<f64>() / k as f64;
    }
    Ok(out)
}

/// The parts of the two-loop n_h external slot, in a^(n_l) units (unit n_h).
#[derive(Clone, Debug, serde::Serialize)]
pub struct ClosedTopGluonResidue {
    /// 4 A² T_F C_F R_F: bare two-loop C_F T_F, including the on-shell mass counterterm.
    pub bare_cf: Laurent,
    /// 4 A² T_F C_A R_A: bare two-loop C_A T_F.
    pub bare_ca: Laurent,
    /// −z₀ z_h: the one-loop residue −a₀ z_h, re-expanded with the gauge part of Z_a.
    pub coupling_reexpansion: Laurent,
    /// The slot value: the sum of the three parts above.
    pub slot: Laurent,
}

impl ClosedTopGluonResidue {
    /// Constants at ln(μ²/m²), each known through ε^last (last ≤ 4).
    pub fn new(colour: ColourFactors, top_mass: f64, mu_squared: f64, last: i32) -> Result<Self, String> {
        if !(top_mass.is_finite() && top_mass > 0. && mu_squared.is_finite() && mu_squared > 0.) {
            return Err("the UV scale μ² and top mass must be finite and positive".into());
        }
        if !(-2..=4).contains(&last) {
            return Err("the closed-top gluon residue is provided from ε⁻² through at most ε⁴".into());
        }
        let ColourFactors { cf, ca, tf } = colour;
        let l = mu_squared.ln() - 2. * top_mass.ln();
        let a = on_shell_factor_series(l, (last + 2) as usize)?;
        let a = Laurent::real(0, &a);
        let a2 = a.mul(&a);
        let rf = Laurent::real(-1, &rational_series(&CMM_EQ22_CF.0, CMM_EQ22_CF.1, &CMM_EQ22_CF.2, last));
        let ra = Laurent::real(-2, &rational_series(&CMM_EQ22_CA.0, CMM_EQ22_CA.1, &CMM_EQ22_CA.2, last));
        let bare_cf = a2.mul(&rf).scale_real(4. * tf * cf).truncate(last);
        let bare_ca = a2.mul(&ra).scale_real(4. * tf * ca).truncate(last);
        let zh = Laurent::new(-1, a.coefficients.iter().map(|v| *v * (4. / 3. * tf)).collect());
        let z0 = Laurent::exact(-1, &[-11. * ca / 3.]);
        let coupling_reexpansion = z0.mul(&zh).scale_real(-1.).truncate(last);
        let slot = bare_cf.add(&bare_ca).add(&coupling_reexpansion);
        Ok(Self { bare_cf, bare_ca, coupling_reexpansion, slot })
    }

    /// The per-TF bare rational functions 4 R_F and 4 R_A (no A² factor) through ε^last.
    pub fn bare_rational_series(last: i32) -> (Laurent, Laurent) {
        let rf = rational_series(&CMM_EQ22_CF.0, CMM_EQ22_CF.1, &CMM_EQ22_CF.2, last);
        let ra = rational_series(&CMM_EQ22_CA.0, CMM_EQ22_CA.1, &CMM_EQ22_CA.2, last);
        (
            Laurent::new(-1, rf.iter().map(|v| C64::new(4. * v, 0.)).collect()),
            Laurent::new(-2, ra.iter().map(|v| C64::new(4. * v, 0.)).collect()),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::renormalization::two_loop::SU3;

    #[test]
    fn rational_functions_have_the_derived_exact_coefficients() {
        // Exact values from the independent Feynman-rule derivation (per T_F A², a₀ units).
        let (rf, ra) = ClosedTopGluonResidue::bare_rational_series(4);
        let cf = [-2., -15., -31. / 2., -223. / 4., -479. / 8., -3551. / 16.];
        let ca = [-1., -5. / 2., 13. / 12., -169. / 72., 1765. / 432., -22801. / 2592., 261709. / 15552.];
        for (k, v) in cf.iter().enumerate() {
            assert!((rf.at(k as i32 - 1).unwrap().re - v).abs() < 1e-13 * v.abs().max(1.));
        }
        for (k, v) in ca.iter().enumerate() {
            assert!((ra.at(k as i32 - 2).unwrap().re - v).abs() < 1e-13 * v.abs().max(1.));
        }
    }

    #[test]
    fn renormalized_slot_matches_czakon_mitov_moch_eq_24() {
        // eq. (24): coefficient of (αs/2π)² n_h T_F; the slot is 4× that.
        for l in [0., 1.3, -2.1] {
            let p2 = PI * PI;
            let cf_ref = [-0.5, -l - 15. / 4.];
            let ca_ref = [35. / 36., 13. / 18. * l - 5. / 8., -1.25 * l + l * l / 9. + 13. / 48. + 13. * p2 / 216.];
            let mu2 = l.exp();
            let cf_only = ClosedTopGluonResidue::new(ColourFactors { cf: 1., ca: 0., tf: 1. }, 1., mu2, 0).unwrap();
            let ca_only = ClosedTopGluonResidue::new(ColourFactors { cf: 0., ca: 1., tf: 1. }, 1., mu2, 0).unwrap();
            for (k, v) in cf_ref.iter().enumerate() {
                assert!((cf_only.slot.at(k as i32 - 1).unwrap().re - 4. * v).abs() < 1e-12);
            }
            assert_eq!(cf_only.slot.at(-2).unwrap().re, 0.);
            for (k, v) in ca_ref.iter().enumerate() {
                assert!((ca_only.slot.at(k as i32 - 2).unwrap().re - 4. * v).abs() < 1e-12, "l={l} k={k}");
            }
        }
    }

    #[test]
    fn abelian_part_is_minus_the_coupling_decoupling_of_the_release() {
        // C_F T_F only: Z_g = Z₃^{-1/2} (abelian Ward identity) makes the slot
        // equal to −(two-loop decoupled Z_a at n_h); the release takes that from
        // Agarwal et al. eqs. (40), (46).
        use crate::families::Channel;
        use crate::renormalization::two_loop::{Monomial, TwoLoopUvScheme};
        let colour = ColourFactors { cf: 1., ca: 0., tf: 1. };
        for mu2 in [0.3, 1., 7.] {
            let s = TwoLoopUvScheme::with_colour(Channel::Gg, 1., mu2, colour).unwrap();
            let za = s.two_loop_constant(2, Monomial::Heavy).unwrap();
            let z3 = ClosedTopGluonResidue::new(colour, 1., mu2, 0).unwrap().slot;
            for p in -2..=0 {
                let d = za.at(p).unwrap() + z3.at(p).unwrap();
                assert!(d.re.abs() + d.im.abs() < 1e-12, "μ²={mu2} p={p}");
            }
        }
        let _ = SU3;
    }
}
