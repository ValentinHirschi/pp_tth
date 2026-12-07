//! UV additions proportional to one light flavour and no closed heavy loop.
//! Common to qq and gg: the pure light contributions to the on-shell
//! massless external-field residues are scaleless. The separate n_l n_h
//! monomial also contains top decoupling and the heavy external-gluon residue.
//! See Agarwal et al., Appendix A.1, <https://arxiv.org/abs/2402.03301>.
use super::{
    BETA0_LIGHT, BETA0_PURE, C64, CA, CF, Channel, PI, QqBorn, REMOVE_LOOP_FACTOR, TF, ZERO,
    light_hard,
};
use crate::renormalization::closed_top_counterterm;
use crate::renormalization::{TopCoupling, UvCounterterms};
use std::array;

/// All entries are amplitude coefficients with a=αs/(4π) stripped, in
/// the MS-bar measure. Supply a single colour/helicity component or the
/// same linear Born projection for every entry. For CDR projections retain
/// the ε-dependent spin sums. Internal mass insertions are m∂/∂m acting
/// on propagators at fixed momenta, external states, scale and Yukawa.
pub struct LightUvInsertions {
    /// Orders ε⁰, ε¹, ε². A fixed HV component only has an ε⁰ entry.
    pub born: [C64; 3],
    pub born_internal_mass: [C64; 3],
    /// Each one-loop bare series is given at ε⁻², ε⁻¹, ε⁰, ε¹.
    /// Omit all closed light and heavy fermion loops in this component.
    pub nonfermion_bare: [C64; 4],
    pub light_bare: [C64; 4],
    pub light_bare_internal_mass: [C64; 4],
}

impl LightUvInsertions {
    /// CDR spin/colour sum of 2⟨M⁰|…⟩ in qq. The only process-dependent
    /// one-loop input is the bare nonfermionic interference with μ and
    /// S_MSbar already included. The light loop factors onto the whole tree.
    pub fn qqbar_cdr(
        born: &QqBorn,
        mu_squared: f64,
        nonfermion_bare: [C64; 4],
    ) -> Result<Self, String> {
        if !mu_squared.is_finite() || mu_squared <= 0. {
            return Err("μ² must be positive and finite".into());
        }
        let tree = [
            C64::new(2. * born.spin_colour_sum, 0.),
            C64::new(2. * born.cdr_spin_colour_sum_eps, 0.),
            ZERO,
        ];
        // Octet colour norm = 2, times the factor 2 of the interference.
        let mass0 = born.helicities.iter().fold(ZERO, |v, h| {
            v + h.amplitude.conj() * h.internal_mass_insertion * 4.
        });
        let mass = [
            mass0,
            C64::new(2. * born.cdr_mass_interference_eps, 0.),
            ZERO,
        ];
        let [r0, r1] = light_hard(Channel::Qqbar, born.s_hat, mu_squared);
        let ratio = [C64::new(BETA0_LIGHT, 0.), r0, r1];
        let dress = |v: [C64; 3]| {
            array::from_fn(|i| {
                let order = i as i32 - 2;
                convolve(&v, 0, &ratio, -1, order)
            })
        };
        Ok(Self {
            born: tree,
            born_internal_mass: mass,
            nonfermion_bare,
            light_bare: dress(tree),
            light_bare_internal_mass: dress(mass),
        })
    }
}

/// Complete pure-n_l bare-to-UV-renormalized **addition** at a², through
/// ε⁰. The separate n_l n_h and n_l² terms have their own counterterms.
/// Weights refer to one light species and omit both powers of a.
pub struct LightUvCounterterms {
    /// ε⁻², ε⁻¹, ε⁰: Born and internal Born mass insertion.
    pub born: [f64; 3],
    pub born_internal_mass: [f64; 3],
    /// ε⁻¹, ε⁰, ε¹, ε², acting on per-light bare one-loop terms.
    pub light_bare: [f64; 4],
    pub light_bare_internal_mass: [f64; 4],
    /// Multiplies the zero-closed-flavour bare amplitude divided by ε.
    pub nonfermion_pole: f64,
}

/// Bare-to-renormalized UV addition for one closed massless and one closed
/// top flavour. z_l is the light MS-bar coupling counterterm and z_h the
/// heavy zero-momentum subtraction. As Zα²|lh = 2 z_l z_h, the qq tree
/// receives 2 z_l z_h. In gg the gluon residues give Zg¹|h=−z_h and
/// Zg²|lh=−z_l z_h: at g_s⁴, two distinct fermion loops in a gluon
/// self-energy are one-particle reducible. Consequently the mixed gg tree
/// term cancels. These coefficients require the *entire* one-loop heavy
/// contribution, including processes with the Higgs coupled to the loop.
pub struct MixedUvCounterterms {
    /// Coefficients of the Born at ε⁻², ε⁻¹, ε⁰.
    pub born: [f64; 3],
    /// Coefficients of the one-loop massless contribution at ε⁻¹, ε⁰, ε¹, ε².
    pub light_bare: [f64; 4],
    /// Coefficient of the one-loop heavy contribution divided by ε.
    pub heavy_pole: f64,
}

impl MixedUvCounterterms {
    pub fn new(channel: Channel, mt: f64, mu_squared: f64) -> Result<Self, String> {
        let heavy = closed_top_counterterm(Channel::Qqbar, mt, mu_squared, TopCoupling::Decoupled)?;
        let h: [f64; 4] = array::from_fn(|i| heavy[i + 1] * REMOVE_LOOP_FACTOR);
        let zl = -BETA0_LIGHT;
        let (tree, light) = match channel {
            Channel::Qqbar => (2. * zl, 2.),
            Channel::Gg => (0., 1.),
        };
        Ok(Self {
            born: array::from_fn(|i| tree * h[i]),
            light_bare: h.map(|v| light * v),
            heavy_pole: 2. * zl,
        })
    }

    /// Born orders 0..2; both bare one-loop inputs −2..1. All inputs use
    /// the MS-bar measure with a stripped and consistent spin/colour projections.
    /// The output multiplies ε⁻⁴, ε⁻³, ε⁻², ε⁻¹, ε⁰.
    pub fn addition(&self, born: &[C64; 3], light: &[C64; 4], heavy: &[C64; 4]) -> [C64; 5] {
        let complex = |v: f64| C64::new(v, 0.);
        array::from_fn(|i| {
            let p = i as i32 - 4;
            convolve(born, 0, &self.born.map(complex), -2, p)
                + convolve(light, -2, &self.light_bare.map(complex), -1, p)
                + convolve(heavy, -2, &[complex(self.heavy_pole)], -1, p)
        })
    }
}

fn convolve<const N: usize, const M: usize>(
    a: &[C64; N],
    lo_a: i32,
    b: &[C64; M],
    lo_b: i32,
    power: i32,
) -> C64 {
    let mut result = ZERO;
    for (i, x) in a.iter().enumerate() {
        let j = power - lo_a - i as i32 - lo_b;
        if let Some(y) = usize::try_from(j).ok().and_then(|j| b.get(j)) {
            result += *x * *y;
        }
    }
    result
}

impl LightUvCounterterms {
    pub fn new(mt: f64, mu_squared: f64) -> Result<Self, String> {
        let one = UvCounterterms::new(Channel::Qqbar, mt, mu_squared, 0, TopCoupling::Decoupled)?;
        let m: [f64; 4] = array::from_fn(|i| one.mass_insertion[i + 1] * REMOVE_LOOP_FACTOR);
        let l = mu_squared.ln() - 2. * mt.ln();
        // ZQ and Zm in Appendix A.1 are expanded in αs/(2π); convert to a².
        let common = 4. * CF * TF;
        let zq = [
            -0.5,
            11. / 12.,
            113. / 24. + 19. * l / 6. + l * l / 2. + PI * PI / 3.,
        ]
        .map(|v| v * common);
        let zm = [
            -0.5,
            5. / 12.,
            71. / 24. + 13. * l / 6. + l * l / 2. + PI * PI / 3.,
        ]
        .map(|v| v * common);
        let beta1f = -TF * (20. * CA / 3. + 4. * CF);
        let za = [2. * BETA0_PURE * BETA0_LIGHT, -beta1f / 2., 0.];
        let za1f = -BETA0_LIGHT;
        // The two on-shell top legs together contribute ZQ; the Yukawa
        // contributes Zm. ZQ¹=Zm¹. No light coefficient multiplies the
        // second internal mass derivative of the Born.
        Ok(Self {
            born: array::from_fn(|i| zq[i] + zm[i] + za[i] + 2. * za1f * m[i]),
            born_internal_mass: array::from_fn(|i| zm[i] + za1f * m[i]),
            light_bare: array::from_fn(|i| 2. * m[i] - if i == 0 { 2. * BETA0_PURE } else { 0. }),
            light_bare_internal_mass: m,
            nonfermion_pole: 2. * za1f,
        })
    }

    /// UV addition in order ε⁻⁴, ε⁻³, ε⁻², ε⁻¹, ε⁰. The bare two-loop
    /// coefficient must already use the same (μ²)^(2ε) MS-bar measure.
    pub fn addition(&self, input: &LightUvInsertions) -> [C64; 5] {
        let complex = |x: f64| C64::new(x, 0.);
        array::from_fn(|k| {
            let e = k as i32 - 4;
            convolve(&input.born, 0, &self.born.map(complex), -2, e)
                + convolve(
                    &input.born_internal_mass,
                    0,
                    &self.born_internal_mass.map(complex),
                    -2,
                    e,
                )
                + convolve(&input.light_bare, -2, &self.light_bare.map(complex), -1, e)
                + convolve(
                    &input.light_bare_internal_mass,
                    -2,
                    &self.light_bare_internal_mass.map(complex),
                    -1,
                    e,
                )
                + convolve(
                    &input.nonfermion_bare,
                    -2,
                    &[complex(self.nonfermion_pole)],
                    -1,
                    e,
                )
        })
    }
}
