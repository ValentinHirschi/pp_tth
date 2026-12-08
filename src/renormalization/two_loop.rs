//! Amplitude-level ultraviolet counterterms for 2⟨M⁰|M⁽²⁾⟩ in q q̄, gg → t t̄ H.
//!
//! Scheme (declared, shared by both channels): αs^(n_l)(μ) in MS-bar with the
//! single massive top subtracted at zero momentum (decoupled), on-shell top
//! mass, Yukawa (Z_y = Z_m) and top-field residue Z_Q, on-shell external
//! residues (Z_q for massless quarks, Z_g for gluons). Expansion parameter
//! a = αs/(4π), MS-bar measure (the bare loop strips (4π)^ε e^(−γ_E ε) and
//! carries (μ²)^ε). The bare amplitude
//!
//!   M = a₀ y₀ [B(m₀) + a₀ M¹(m₀) + a₀² M²(m₀)],   a₀ = a Z_a, m₀ = m Z_m,
//!
//! times Z_ext Z_Q gives, at a² relative to the Born,
//!
//!   M²_ren = M² + (z_a¹ + Z¹) M¹ + δ¹ D M¹ + Z¹ δ¹ D B + δ² D B
//!            + ½ (δ¹)² D² B + Z² B,
//!
//! with Z = Z_ext Z_Q Z_a Z_y, δ = Z_m − 1, D = m ∂/∂m on internal top
//! propagators only (momenta, external wavefunctions and Htt fixed) and
//! D² = m² ∂²/∂m². Every one-loop constant is split into its gauge (n_l⁰n_h⁰),
//! per-light and per-heavy part; products are graded into the six monomials
//! 1, n_l, n_h, n_l², n_l n_h, n_h².
//!
//! Two-loop constants: all six monomials are complete in q q̄ and in gg. The
//! gg n_h external residue (closed-top C_F T_F and C_A T_F, arXiv:0707.4139
//! eq. (22), independently re-derived from Feynman rules) comes from
//! [`super::closed_top_gluon_residue`]. Process inputs (D M¹ per flavour,
//! D² B, the bare one-loop amplitudes) are still required where no native or
//! published source supplies them; missing inputs are reported, not guessed,
//! and the affected totals stay withheld.
//!
//! The map is linear in its inputs, so it applies equally to one colour/helicity
//! component, an HV or a CDR spin sum (with ε-dependent projections). Series
//! track their depth: an output coefficient is only produced where all
//! contributing inputs are known.
//!
//! Sources: one-loop as in [`super::UvCounterterms`] and
//! [`super::closed_top_counterterm`]; two-loop on-shell Z_q, Z_Q, Z_m and the
//! decoupling constant ζ from Agarwal et al., App. A.1, eqs. (39)–(46)
//! (<https://arxiv.org/abs/2402.03301>, v3), see [`PublishedTwoLoopConstants`].
//! Their constants are quoted in (αs/2π)² and in α^(n_l+1); here they are
//! multiplied by 4 and re-expanded in a^(n_l) (the ζ¹ δ¹ terms below).

use super::{CA, CF, Channel, LOOP_FACTOR, TF, ZERO, ZETA_3, on_shell_factor};
use super::closed_top_gluon_residue::ClosedTopGluonResidue;
use crate::amplitude::{C64, GG_COLOUR_GRAM, GgBorn, QqBorn, colour_inner_product, evanescent_spin_states};
use serde::Serialize;
use std::f64::consts::PI;

/// Depth marker for exactly known series (all higher coefficients vanish).
const EXACT: i32 = 1 << 20;
const EULER: f64 = 0.577_215_664_901_532_9;

/// Truncated Laurent series in ε. Coefficients from `lowest` upward; entries
/// beyond the stored vector are zero; nothing is known above `last`.
#[derive(Clone, Debug, Serialize)]
pub struct Laurent {
    pub lowest: i32,
    pub last: i32,
    pub coefficients: Vec<C64>,
}

impl Laurent {
    /// Known exactly through `lowest + len − 1`.
    pub fn new(lowest: i32, coefficients: Vec<C64>) -> Self {
        let last = lowest + coefficients.len() as i32 - 1;
        Self { lowest, last, coefficients }
    }
    pub fn real(lowest: i32, values: &[f64]) -> Self {
        Self::new(lowest, values.iter().map(|&v| C64::new(v, 0.)).collect())
    }
    /// A finite polynomial in ε whose higher coefficients vanish identically.
    pub fn exact(lowest: i32, values: &[f64]) -> Self {
        Self { last: EXACT, ..Self::real(lowest, values) }
    }
    pub fn zero() -> Self {
        Self { lowest: 0, last: EXACT, coefficients: Vec::new() }
    }
    pub fn is_exact_zero(&self) -> bool {
        self.last >= EXACT / 2 && self.coefficients.iter().all(|c| *c == ZERO)
    }
    pub fn at(&self, power: i32) -> Option<C64> {
        if power > self.last {
            return None;
        }
        Some(
            usize::try_from(power - self.lowest)
                .ok()
                .and_then(|i| self.coefficients.get(i).copied())
                .unwrap_or(ZERO),
        )
    }
    /// Coefficients from `from` through `to`; None where unknown.
    pub fn window(&self, from: i32, to: i32) -> Vec<Option<C64>> {
        (from..=to).map(|p| self.at(p)).collect()
    }
    pub fn truncate(mut self, last: i32) -> Self {
        self.last = self.last.min(last);
        let keep = (self.last - self.lowest + 1).max(0) as usize;
        self.coefficients.truncate(keep);
        self
    }
    pub fn scale(&self, f: C64) -> Self {
        if f == ZERO {
            return Self::zero();
        }
        Self {
            lowest: self.lowest,
            last: self.last,
            coefficients: self.coefficients.iter().map(|c| *c * f).collect(),
        }
    }
    pub fn scale_real(&self, f: f64) -> Self {
        self.scale(C64::new(f, 0.))
    }
    pub fn add(&self, o: &Self) -> Self {
        if self.is_exact_zero() {
            return o.clone();
        }
        if o.is_exact_zero() {
            return self.clone();
        }
        let lowest = self.lowest.min(o.lowest);
        let last = self.last.min(o.last);
        let top = last.min(
            (self.lowest + self.coefficients.len() as i32 - 1)
                .max(o.lowest + o.coefficients.len() as i32 - 1),
        );
        let coefficients = (lowest..=top)
            .map(|p| self.at(p).unwrap_or(ZERO) + o.at(p).unwrap_or(ZERO))
            .collect();
        Self { lowest, last, coefficients }
    }
    pub fn mul(&self, o: &Self) -> Self {
        if self.is_exact_zero() || o.is_exact_zero() {
            return Self::zero();
        }
        let lowest = self.lowest + o.lowest;
        let last = (self.last.saturating_add(o.lowest)).min(o.last.saturating_add(self.lowest));
        let top = (self.lowest + self.coefficients.len() as i32 - 1)
            + (o.lowest + o.coefficients.len() as i32 - 1);
        let top = top.min(last);
        let coefficients = (lowest..=top)
            .map(|p| {
                let mut v = ZERO;
                for (i, a) in self.coefficients.iter().enumerate() {
                    let q = p - self.lowest - i as i32;
                    if let Some(b) = usize::try_from(q - o.lowest)
                        .ok()
                        .and_then(|j| o.coefficients.get(j))
                    {
                        v += *a * *b;
                    }
                }
                v
            })
            .collect();
        Self { lowest, last, coefficients }
    }
}

/// One-loop flavour grading of a constant or amplitude.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Flavour {
    /// No closed fermion loop (n_l⁰ n_h⁰).
    Gauge,
    /// Coefficient of n_l (one closed massless quark).
    Light,
    /// Coefficient of n_h (one closed top).
    Heavy,
}
pub const FLAVOURS: [Flavour; 3] = [Flavour::Gauge, Flavour::Light, Flavour::Heavy];

/// Flavour monomial of a two-loop coefficient, each for unit multiplicity.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Monomial {
    Gauge,
    Light,
    Heavy,
    LightSquared,
    LightHeavy,
    HeavySquared,
}
pub const MONOMIALS: [Monomial; 6] = [
    Monomial::Gauge,
    Monomial::Light,
    Monomial::Heavy,
    Monomial::LightSquared,
    Monomial::LightHeavy,
    Monomial::HeavySquared,
];

impl Monomial {
    pub fn of(a: Flavour, b: Flavour) -> Self {
        use Flavour::*;
        match (a, b) {
            (Gauge, Gauge) => Self::Gauge,
            (Gauge, Light) | (Light, Gauge) => Self::Light,
            (Gauge, Heavy) | (Heavy, Gauge) => Self::Heavy,
            (Light, Light) => Self::LightSquared,
            (Light, Heavy) | (Heavy, Light) => Self::LightHeavy,
            (Heavy, Heavy) => Self::HeavySquared,
        }
    }
    /// Single-flavour monomials coincide with a one-loop grading.
    pub fn single(self) -> Option<Flavour> {
        match self {
            Self::Gauge => Some(Flavour::Gauge),
            Self::Light => Some(Flavour::Light),
            Self::Heavy => Some(Flavour::Heavy),
            _ => None,
        }
    }
    pub fn label(self) -> &'static str {
        match self {
            Self::Gauge => "n_l^0 n_h^0",
            Self::Light => "n_l",
            Self::Heavy => "n_h",
            Self::LightSquared => "n_l^2",
            Self::LightHeavy => "n_l n_h",
            Self::HeavySquared => "n_h^2",
        }
    }
}

/// Counterterm contributions, in the order of the module formula.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Kind {
    /// (z_a¹ + Z¹) ⊗ M¹: coupling and field factors on the bare one-loop amplitude.
    OneLoopCouplingAndField,
    /// δ¹ D M¹: one-loop mass insertion (needs the one-loop mass derivative).
    OneLoopMassInsertion,
    /// Z¹ δ¹ D B: one-loop factors times the Born mass insertion.
    BornMassTimesOneLoopFactor,
    /// δ² D B: two-loop mass counterterm on the Born.
    BornMassTwoLoop,
    /// ½ (δ¹)² D² B: second Born mass derivative.
    BornSecondMassDerivative,
    /// Z² B: two-loop coupling, field and Yukawa product on the Born.
    BornTwoLoopConstant,
}
pub const KINDS: [Kind; 6] = [
    Kind::OneLoopCouplingAndField,
    Kind::OneLoopMassInsertion,
    Kind::BornMassTimesOneLoopFactor,
    Kind::BornMassTwoLoop,
    Kind::BornSecondMassDerivative,
    Kind::BornTwoLoopConstant,
];

/// The projected inputs of one linear observable (one colour/helicity
/// component, or an HV or CDR spin sum of 2⟨B|·⟩). The same normalization
/// and loop factor must be used throughout: Born-type entries carry no loop
/// factor, one-loop entries one, and the result two.
#[derive(Clone, Debug, Default)]
pub struct UvProjection {
    /// Projection of the Born (lowest power 0).
    pub born: Option<Laurent>,
    /// Projection of D B.
    pub born_mass: Option<Laurent>,
    /// Projection of D² B = m² ∂²B/∂m².
    pub born_second_mass: Option<Laurent>,
    /// Bare one-loop projections per flavour, indexed like [`FLAVOURS`].
    pub one_loop: [Option<Laurent>; 3],
    /// Projections of D M¹ per flavour.
    pub one_loop_mass: [Option<Laurent>; 3],
}

impl UvProjection {
    /// Every input known and identically zero: the base for a linear response.
    pub fn zeros() -> Self {
        let z = || Some(Laurent::zero());
        Self {
            born: z(),
            born_mass: z(),
            born_second_mass: z(),
            one_loop: [z(), z(), z()],
            one_loop_mass: [z(), z(), z()],
        }
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct KindTerm {
    pub kind: Kind,
    /// None when an input or constant is missing.
    pub value: Option<Laurent>,
    pub missing: Vec<String>,
    /// True when the term vanishes identically in this monomial.
    pub absent: bool,
}

#[derive(Clone, Debug, Serialize)]
pub struct MonomialAddition {
    pub monomial: Monomial,
    pub label: &'static str,
    pub terms: Vec<KindTerm>,
    /// Sum of all terms, available only when no term is missing.
    pub total: Option<Laurent>,
    pub missing: Vec<String>,
}

impl MonomialAddition {
    pub fn term(&self, kind: Kind) -> &KindTerm {
        self.terms.iter().find(|t| t.kind == kind).expect("all kinds present")
    }
}

/// A constant per flavour (one loop) or per monomial (two loops).
type PerFlavour = [Laurent; 3];

/// Colour factors of the gauge group. SU(3) is [`SU3`]; other values are used
/// to isolate a colour structure (for example C_F=0 keeps the C_A part of a
/// monomial that is linear in C_F and C_A).
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct ColourFactors {
    pub cf: f64,
    pub ca: f64,
    pub tf: f64,
}
pub const SU3: ColourFactors = ColourFactors { cf: CF, ca: CA, tf: TF };

/// Two-loop on-shell and decoupling coefficients of Agarwal et al., App. A.1,
/// eqs. (43)–(46), at l = ln(μ²/m²), in their normalization: the coefficient
/// of (αs/2π)² after removing the colour prefactor printed in eq. (39)/(40).
/// Each series is ε⁻²..ε⁰ (ζ⁽²⁾ only ε⁰) and nothing is known beyond ε⁰.
///
/// Transcription note: the printed C_F² and C_A terms contain `4 ln(2π²)` and
/// `−2 ln(2π²)` (Z_Q) and `2 ln(2π²)`, `−ln(2π²)` (Z_m). These are read as
/// π² ln 2 multiples; the reading is fixed by the independent pole-mass
/// control (Gray, Broadhurst, Grafe, Schilcher 1990), see the tests.
#[derive(Clone, Debug, Serialize)]
pub struct PublishedTwoLoopConstants {
    /// δ_{Z_q,n_h}: massless-quark residue, coefficient of C_F T_F n_h.
    pub zq_nh: Laurent,
    /// δ_{Z_Q,·}: top residue, coefficients of C_F C_F, C_F C_A, C_F T_F n_h, C_F T_F n_l.
    pub z_top_cf: Laurent,
    pub z_top_ca: Laurent,
    pub z_top_nh: Laurent,
    pub z_top_nl: Laurent,
    /// δ_{Z_m,·}: on-shell mass, same colour prefactors as Z_Q.
    pub zm_cf: Laurent,
    pub zm_ca: Laurent,
    pub zm_nh: Laurent,
    pub zm_nl: Laurent,
    /// δ_ζ⁽²⁾ = (4/9)T_F n_h l² + C_F ζ_cf + C_A ζ_ca, coefficient of T_F n_h.
    pub zeta_cf: Laurent,
    pub zeta_ca: Laurent,
}

impl PublishedTwoLoopConstants {
    pub fn new(l: f64) -> Self {
        let p2 = PI * PI;
        let x = p2 * std::f64::consts::LN_2;
        let s = |v: [f64; 3]| Laurent::real(-2, &v);
        Self {
            zq_nh: s([0., 0.25, 0.5 * l - 5. / 24.]),
            z_top_cf: s([
                9. / 8.,
                51. / 16. + 9. / 4. * l,
                433. / 32. + 51. / 8. * l + 9. / 4. * l * l - 49. * p2 / 16. + 4. * x - 6. * ZETA_3,
            ]),
            z_top_ca: s([
                11. / 8.,
                -127. / 48.,
                -1705. / 96. - 215. / 24. * l - 11. / 8. * l * l + 5. * p2 / 4. - 2. * x + 3. * ZETA_3,
            ]),
            z_top_nh: s([0., 0.25 + l, 947. / 72. + 11. / 6. * l + 1.5 * l * l - 5. * p2 / 4.]),
            z_top_nl: s([-0.5, 11. / 12., 113. / 24. + 19. / 6. * l + 0.5 * l * l + p2 / 3.]),
            zm_cf: s([
                9. / 8.,
                45. / 16. + 9. / 4. * l,
                199. / 32. + 45. / 8. * l + 9. / 4. * l * l - 17. * p2 / 16. + 2. * x - 3. * ZETA_3,
            ]),
            zm_ca: s([
                11. / 8.,
                -97. / 48.,
                -1111. / 96. - 185. / 24. * l - 11. / 8. * l * l + p2 / 3. - x + 1.5 * ZETA_3,
            ]),
            zm_nh: s([-0.5, 5. / 12., 143. / 24. + 13. / 6. * l + 0.5 * l * l - 2. * p2 / 3.]),
            zm_nl: s([-0.5, 5. / 12., 71. / 24. + 13. / 6. * l + 0.5 * l * l + p2 / 3.]),
            zeta_cf: Laurent::real(0, &[15. / 4. + l]),
            zeta_ca: Laurent::real(0, &[-8. / 9. + 5. / 3. * l]),
        }
    }
}

/// Prepared renormalization constants at fixed channel, top mass and scale.
#[derive(Clone, Debug)]
pub struct TwoLoopUvScheme {
    pub channel: Channel,
    pub top_mass: f64,
    pub mu_squared: f64,
    pub colour: ColourFactors,
    /// Coupling, residue and Yukawa factors in the order (ext, Q, a, y).
    one: [PerFlavour; 4],
    /// The mass counterterm δ¹ (gauge only).
    delta1: Laurent,
    two: [[Option<Laurent>; 6]; 4],
    delta2: [Option<Laurent>; 6],
}

pub const SCHEME: &str = "αs^(n_l)(μ) MS-bar with the massive top subtracted at zero momentum; on-shell top mass, Yukawa (Z_y=Z_m), top residue and external residues; a=αs/(4π), MS-bar measure with (μ²)^ε per loop; HV or CDR follows the supplied projections";

/// Last ε power of the wired two-loop gg closed-top gluon residue (the
/// deepest order [`ClosedTopGluonResidue`] provides).
const RESIDUE_LAST: i32 = 4;

/// Index of the coupling factor in (ext, Q, a, y).
const COUPLING: usize = 2;

fn idx(f: Flavour) -> usize {
    match f {
        Flavour::Gauge => 0,
        Flavour::Light => 1,
        Flavour::Heavy => 2,
    }
}
fn midx(m: Monomial) -> usize {
    MONOMIALS.iter().position(|x| *x == m).expect("listed")
}

impl TwoLoopUvScheme {
    pub fn new(channel: Channel, top_mass: f64, mu_squared: f64) -> Result<Self, String> {
        Self::with_colour(channel, top_mass, mu_squared, SU3)
    }

    pub fn with_colour(channel: Channel, top_mass: f64, mu_squared: f64, colour: ColourFactors) -> Result<Self, String> {
        let ColourFactors { cf, ca, tf } = colour;
        let a = on_shell_factor(top_mass, mu_squared)?;
        let l = mu_squared.ln() - 2. * top_mass.ln();
        let beta0_pure = 11. * ca / 3.;
        let beta0_light = -4. * tf / 3.;
        // δZm = δZQ = −CF A (3−2ε)/(ε(1−2ε)), known through ε².
        let mass: Vec<f64> = (0..4)
            .map(|k| (0..=k).map(|j| [3., 4., 8., 16.][j] * a[k - j]).sum::<f64>())
            .collect();
        let delta1 = Laurent::real(-1, &mass).scale_real(-cf);
        let zh = Laurent::real(-1, &a).scale_real(4. / 3. * tf);
        // ζ¹ = z_h − z_l: the decoupling part of the heavy coupling factor.
        let zeta1 = Laurent::real(0, &a[1..]).scale_real(4. / 3. * tf);
        let z0 = Laurent::exact(-1, &[-beta0_pure]);
        let zl = Laurent::exact(-1, &[-beta0_light]);
        let zero = Laurent::zero;
        let ext_heavy = match channel {
            Channel::Gg => zh.scale_real(-1.),
            Channel::Qqbar => zero(),
        };
        let one = [
            // Massless on-shell residues: pure and light parts are scaleless.
            [zero(), zero(), ext_heavy],
            [delta1.clone(), zero(), zero()],
            [z0.clone(), zl.clone(), zh.clone()],
            [delta1.clone(), zero(), zero()],
        ];
        // Two-loop constants per monomial (Gauge, Light, Heavy, LL, LH, HH).
        // Published values are per (αs/2π)² in α^(n_l+1): ×4, and the one-loop
        // Z_Q, Z_m re-expanded in a^(n_l) add ζ¹ δ¹ at n_h.
        let p = PublishedTwoLoopConstants::new(l);
        let four = |x: &Laurent, f: f64| x.scale_real(4. * f);
        let zq_gauge = four(&p.z_top_cf, cf * cf).add(&four(&p.z_top_ca, cf * ca));
        let zq_light = four(&p.z_top_nl, cf * tf);
        let zq_heavy = four(&p.z_top_nh, cf * tf).add(&zeta1.mul(&delta1));
        let zm_gauge = four(&p.zm_cf, cf * cf).add(&four(&p.zm_ca, cf * ca));
        let zm_light = four(&p.zm_nl, cf * tf);
        let zm_heavy = four(&p.zm_nh, cf * tf).add(&zeta1.mul(&delta1));
        let beta1_pure = 34. / 3. * ca * ca;
        let beta1_light = -tf * (20. * ca / 3. + 4. * cf);
        // MS-bar Z_a = 1 − β0/ε a + (β0²/ε² − β1/(2ε)) a². Decoupling the
        // single top makes Z_a = Z_a^(n_l)/(1 − a z_h) at the orders with
        // at least one light or a second heavy loop (no 1PI diagram with two
        // distinct closed loops exists at two loops). At n_h, a₀ = a ζ
        // Z_a^(n_l+1)(ζ a) gives 2 z₀ z_h − β1_h/(2ε) + ζ⁽²⁾ (eqs. 40, 46).
        let za_gauge = z0.mul(&z0).add(&Laurent::exact(-1, &[-beta1_pure / 2.]));
        let za_light = z0.mul(&zl).scale_real(2.).add(&Laurent::exact(-1, &[-beta1_light / 2.]));
        let za_heavy = z0
            .mul(&zh)
            .scale_real(2.)
            .add(&Laurent::exact(-1, &[-beta1_light / 2.]))
            .add(&four(&p.zeta_cf, tf * cf))
            .add(&four(&p.zeta_ca, tf * ca));
        let za_ll = zl.mul(&zl);
        let za_lh = zl.mul(&zh).scale_real(2.);
        let za_hh = zh.mul(&zh);
        // Gluon residue Z_g = 1/(1 + Π_h(0)) with Π_h ∝ a₀: Z_g² gets
        // −z_l z_h from a₀ = a Z_a and z_h² − z_h² = 0 at n_h².
        let (ext_heavy2, ext_lh, ext_hh) = match channel {
            // Two-loop closed-top gluon residue (C_F T_F, C_A T_F) at n_h,
            // with −z₀ z_h from a₀ = a Z_a, from ε⁻² through ε^RESIDUE_LAST.
            Channel::Gg => (
                Some(ClosedTopGluonResidue::new(colour, top_mass, mu_squared, RESIDUE_LAST)?.slot),
                Some(zl.mul(&zh).scale_real(-1.)),
                Some(zero()),
            ),
            Channel::Qqbar => (Some(four(&p.zq_nh, cf * tf)), Some(zero()), Some(zero())),
        };
        let two = [
            // ext: pure light parts scaleless.
            [Some(zero()), Some(zero()), ext_heavy2, Some(zero()), ext_lh, ext_hh],
            [Some(zq_gauge), Some(zq_light), Some(zq_heavy), Some(zero()), Some(zero()), Some(zero())],
            [Some(za_gauge), Some(za_light), Some(za_heavy), Some(za_ll), Some(za_lh), Some(za_hh)],
            [Some(zm_gauge.clone()), Some(zm_light.clone()), Some(zm_heavy.clone()), Some(zero()), Some(zero()), Some(zero())],
        ];
        let delta2 = [Some(zm_gauge), Some(zm_light), Some(zm_heavy), Some(zero()), Some(zero()), Some(zero())];
        Ok(Self {
            channel,
            top_mass,
            mu_squared,
            colour,
            one,
            delta1,
            two,
            delta2,
        })
    }

    /// The two-loop constant of one factor (0 ext, 1 Q, 2 a, 3 y) and the mass
    /// counterterm δ², in a^(n_l) units, for inspection and controls.
    pub fn two_loop_constant(&self, factor: usize, m: Monomial) -> Option<Laurent> {
        self.two[factor][midx(m)].clone()
    }
    pub fn two_loop_mass(&self, m: Monomial) -> Option<Laurent> {
        self.delta2[midx(m)].clone()
    }
    /// The one-loop constant of one factor and flavour, and δ¹.
    pub fn one_loop_constant(&self, factor: usize, f: Flavour) -> Laurent {
        self.one[factor][idx(f)].clone()
    }
    pub fn one_loop_mass(&self) -> Laurent {
        self.delta1.clone()
    }

    /// Z¹ = Σ factors, per flavour.
    fn z1(&self, f: Flavour) -> Laurent {
        // Both gluon legs together give -z_h and the coupling gives +z_h at every order.
        if self.channel == Channel::Gg && f == Flavour::Heavy {
            return Laurent::zero();
        }
        (0..4).fold(Laurent::zero(), |s, i| s.add(&self.one[i][idx(f)]))
    }
    /// z_a¹ + Z¹, the factor multiplying the bare one-loop amplitude.
    pub fn one_loop_factor(&self, f: Flavour) -> Laurent {
        self.z1(f).add(&self.one[COUPLING][idx(f)])
    }
    /// Z² for a monomial: own two-loop parts plus cross products i<j.
    fn z2(&self, m: Monomial) -> Result<Laurent, Vec<String>> {
        // At hh the coupling and external-leg product give z_h² - z_h².
        // At lh the corresponding sum is 2 z_l z_h - z_l z_h - z_l z_h.
        if self.channel == Channel::Gg && matches!(m, Monomial::HeavySquared | Monomial::LightHeavy) {
            return Ok(Laurent::zero());
        }
        let mut total = Laurent::zero();
        let mut missing = Vec::new();
        let names = ["external residue", "top residue", "coupling", "Yukawa"];
        for (i, name) in names.iter().enumerate() {
            match &self.two[i][midx(m)] {
                Some(v) => total = total.add(v),
                None => missing.push(format!("two-loop {name} constant at {}", m.label())),
            }
        }
        for i in 0..4 {
            for j in i + 1..4 {
                for f in FLAVOURS {
                    for g in FLAVOURS {
                        if Monomial::of(f, g) == m {
                            total = total.add(&self.one[i][idx(f)].mul(&self.one[j][idx(g)]));
                        }
                    }
                }
            }
        }
        if missing.is_empty() { Ok(total) } else { Err(missing) }
    }

    /// One-loop factor of a flavour, for reuse and inspection (a-units).
    pub fn one_loop_constants(&self) -> serde_json::Value {
        let show = |l: &Laurent| l.clone().truncate(2);
        serde_json::json!({
            "Z1_total": FLAVOURS.map(|f| show(&self.z1(f))),
            "one_loop_amplitude_factor": FLAVOURS.map(|f| show(&self.one_loop_factor(f))),
            "delta_m1": show(&self.delta1),
        })
    }

    /// Bare-to-renormalized two-loop addition for every monomial, with the
    /// loop factor ℓ applied to one-loop constants and ℓ² to two-loop ones.
    /// Use ℓ=1 for a-stripped inputs or 1/(16π²) for the native unit-coupling
    /// convention in which M¹ carries one and M² two factors of ℓ.
    pub fn addition(&self, p: &UvProjection, loop_factor: f64) -> Vec<MonomialAddition> {
        let one = |x: Laurent| x.scale_real(loop_factor);
        let two = |x: Laurent| x.scale_real(loop_factor * loop_factor);
        let need = |v: &Option<Laurent>, what: &str, miss: &mut Vec<String>| -> Option<Laurent> {
            if v.is_none() {
                miss.push(what.to_string());
            }
            v.clone()
        };
        MONOMIALS
            .iter()
            .map(|&m| {
                let mut terms = Vec::new();
                // (z_a¹ + Z¹) ⊗ M¹
                {
                    let mut missing = Vec::new();
                    let mut sum = Some(Laurent::zero());
                    let mut absent = true;
                    for f in FLAVOURS {
                        for g in FLAVOURS {
                            if Monomial::of(f, g) != m {
                                continue;
                            }
                            let c = self.one_loop_factor(f);
                            if c.is_exact_zero() {
                                continue;
                            }
                            absent = false;
                            let input = need(
                                &p.one_loop[idx(g)],
                                &format!("bare one-loop {:?} amplitude", g).to_lowercase(),
                                &mut missing,
                            );
                            sum = match (sum, input) {
                                (Some(s), Some(v)) => Some(s.add(&one(c).mul(&v))),
                                _ => None,
                            };
                        }
                    }
                    terms.push(KindTerm { kind: Kind::OneLoopCouplingAndField, value: sum, missing, absent });
                }
                // δ¹ D M¹ (δ¹ is gauge).
                terms.push(match m.single() {
                    Some(f) if !self.delta1.is_exact_zero() => {
                        let mut missing = Vec::new();
                        let v = need(
                            &p.one_loop_mass[idx(f)],
                            &format!("one-loop {} mass derivative D M1", format!("{f:?}").to_lowercase()),
                            &mut missing,
                        )
                        .map(|v| one(self.delta1.clone()).mul(&v));
                        KindTerm { kind: Kind::OneLoopMassInsertion, value: v, missing, absent: false }
                    }
                    _ => absent_term(Kind::OneLoopMassInsertion),
                });
                // Z¹ δ¹ D B
                terms.push(match m.single() {
                    Some(f) if !self.delta1.is_exact_zero() && !self.z1(f).is_exact_zero() => {
                        let mut missing = Vec::new();
                        let v = need(&p.born_mass, "Born mass derivative D B", &mut missing)
                            .map(|v| two(self.z1(f).mul(&self.delta1)).mul(&v));
                        KindTerm { kind: Kind::BornMassTimesOneLoopFactor, value: v, missing, absent: false }
                    }
                    _ => absent_term(Kind::BornMassTimesOneLoopFactor),
                });
                // δ² D B
                terms.push(match &self.delta2[midx(m)] {
                    Some(d) if d.is_exact_zero() => absent_term(Kind::BornMassTwoLoop),
                    Some(d) => {
                        let mut missing = Vec::new();
                        let v = need(&p.born_mass, "Born mass derivative D B", &mut missing)
                            .map(|v| two(d.clone()).mul(&v));
                        KindTerm { kind: Kind::BornMassTwoLoop, value: v, missing, absent: false }
                    }
                    None => KindTerm {
                        kind: Kind::BornMassTwoLoop,
                        value: None,
                        missing: vec![format!("two-loop on-shell mass constant at {}", m.label())],
                        absent: false,
                    },
                });
                // ½ (δ¹)² D² B
                terms.push(if m == Monomial::Gauge && !self.delta1.is_exact_zero() {
                    let mut missing = Vec::new();
                    let v = need(&p.born_second_mass, "Born second mass derivative D2 B", &mut missing)
                        .map(|v| two(self.delta1.mul(&self.delta1).scale_real(0.5)).mul(&v));
                    KindTerm { kind: Kind::BornSecondMassDerivative, value: v, missing, absent: false }
                } else {
                    absent_term(Kind::BornSecondMassDerivative)
                });
                // Z² B
                terms.push(match self.z2(m) {
                    Ok(z) if z.is_exact_zero() => absent_term(Kind::BornTwoLoopConstant),
                    Ok(z) => {
                        let mut missing = Vec::new();
                        let v = need(&p.born, "Born projection", &mut missing).map(|b| two(z).mul(&b));
                        KindTerm { kind: Kind::BornTwoLoopConstant, value: v, missing, absent: false }
                    }
                    Err(missing) => KindTerm { kind: Kind::BornTwoLoopConstant, value: None, missing, absent: false },
                });
                let missing: Vec<String> = terms.iter().flat_map(|t| t.missing.clone()).collect();
                let total = if missing.is_empty() {
                    Some(
                        terms
                            .iter()
                            .filter_map(|t| t.value.as_ref())
                            .fold(Laurent::zero(), |s, v| s.add(v)),
                    )
                } else {
                    None
                };
                MonomialAddition { monomial: m, label: m.label(), terms, total, missing }
            })
            .collect()
    }
}

fn absent_term(kind: Kind) -> KindTerm {
    KindTerm { kind, value: Some(Laurent::zero()), missing: Vec::new(), absent: true }
}

/// exp of a real power series with zero constant term, through `n` terms.
fn exp_series(x: &[f64]) -> Vec<f64> {
    let n = x.len();
    let mut out = vec![0.; n];
    out[0] = 1.;
    // y' = x' y  ⇒  k y_k = Σ_{j=1..k} j x_j y_{k−j}
    for k in 1..n {
        out[k] = (1..=k).map(|j| j as f64 * x[j] * out[k - j]).sum::<f64>() / k as f64;
    }
    out
}

/// Analytic one-loop massless-quark factors for unit n_l, in a-units with the
/// MS-bar measure (no loop factor), through ε³:
/// qq: M¹_l = P B with P = −2T_F (D−2)/(D−1) B̂₀(s);
/// gg: M¹_l = W J [Tᵃ,Tᵇ] with W = 2T_F (D−4)/((D−2)(D−1)) B̂₀(s), J the
/// light-quark commutator current of [`GgBorn`]. B̂₀ = e^{γε}Γ(ε)Γ(1−ε)²/Γ(2−2ε)
/// (−s/μ²−i0)^{−ε}. The ratios of D follow from the triangle and self-energy
/// projections documented in `GgLightQuarkProjection::prepare`.
pub fn massless_one_loop_factors(s_hat: f64, mu_squared: f64) -> Result<(Laurent, Laurent), String> {
    if !(s_hat > 0. && s_hat.is_finite() && mu_squared > 0. && mu_squared.is_finite()) {
        return Err("timelike s and positive μ² required".into());
    }
    let n = 6; // ε⁰..ε⁵ of the regular part, giving B̂₀ through ε⁴
    let zeta = |k: usize| -> f64 {
        match k {
            2 => PI * PI / 6.,
            3 => ZETA_3,
            4 => PI.powi(4) / 90.,
            5 => 1.036_927_755_143_369_9,
            _ => unreachable!(),
        }
    };
    // ln[e^{γε}Γ(1+ε)Γ(1−ε)²/Γ(1−2ε)] = Σ_k [(−1)^k + 2 − 2^k] ζ_k ε^k / k
    let mut log = vec![0.; n];
    for (k, v) in log.iter_mut().enumerate().skip(2) {
        let sign = if k % 2 == 0 { 1. } else { -1. };
        *v = (sign + 2. - 2f64.powi(k as i32)) * zeta(k) / k as f64;
    }
    let gamma = exp_series(&log);
    // (−s/μ² − i0)^{−ε} = exp(−ε Lc), Lc = ln(s/μ²) − iπ.
    let lc = C64::new((s_hat / mu_squared).ln(), -PI);
    let mut power = vec![C64::new(1., 0.)];
    for k in 1..n {
        power.push(power[k - 1] * (-lc) * (1. / k as f64));
    }
    let gamma = Laurent::new(0, gamma.iter().map(|&v| C64::new(v, 0.)).collect());
    let power = Laurent::new(0, power);
    // 1/(1−2ε)
    let geometric = Laurent::new(0, (0..n).map(|k| C64::new(2f64.powi(k as i32), 0.)).collect());
    let b0 = Laurent::exact(-1, &[1.]).mul(&gamma).mul(&power).mul(&geometric);
    // −2T_F(2−2ε)/(3−2ε) and 2T_F(−2ε)/((2−2ε)(3−2ε)) as power series.
    let inv3 = Laurent::new(0, (0..n).map(|k| C64::new((2. / 3f64).powi(k as i32) / 3., 0.)).collect());
    let inv1 = Laurent::new(0, (0..n).map(|_| C64::new(1., 0.)).collect()); // 1/(1−ε)
    let p = Laurent::exact(0, &[-4. * TF, 4. * TF]).mul(&inv3).mul(&b0);
    let w = Laurent::exact(1, &[-2. * TF]).mul(&inv1).mul(&inv3).mul(&b0);
    Ok((p.truncate(3), w.truncate(3)))
}

/// Born-side projections for one channel. `bb`, `b_db`, `b_j` are
/// 2⟨B|B⟩, 2⟨B|DB⟩, 2⟨B|J[Tᵃ,Tᵇ]⟩ (gg only), colour-summed and
/// unaveraged. HV uses the 16 four-dimensional helicities (exact in ε);
/// CDR adds the ε-dependent polarization multiplicities through ε².
#[derive(Clone, Debug, Serialize)]
pub struct BornProjections {
    pub hv_bb: Laurent,
    pub hv_b_db: Laurent,
    pub hv_b_j: Option<Laurent>,
    pub cdr_bb: Laurent,
    pub cdr_b_db: Laurent,
    pub cdr_b_j: Option<Laurent>,
}

impl BornProjections {
    pub fn qqbar(born: &QqBorn) -> Self {
        let bb = 2. * born.spin_colour_sum;
        // Octet colour norm 2, times the factor 2 of the interference.
        let bdb = born
            .helicities
            .iter()
            .fold(ZERO, |v, h| v + h.amplitude.conj() * h.internal_mass_insertion * 4.);
        Self {
            hv_bb: Laurent::exact(0, &[bb]),
            hv_b_db: Laurent { last: EXACT, ..Laurent::new(0, vec![bdb]) },
            hv_b_j: None,
            cdr_bb: Laurent::exact(0, &[bb, 2. * born.cdr_spin_colour_sum_eps]),
            cdr_b_db: Laurent {
                last: EXACT,
                ..Laurent::new(0, vec![bdb, C64::new(2. * born.cdr_mass_interference_eps, 0.)])
            },
            cdr_b_j: None,
        }
    }

    pub fn gg(born: &GgBorn) -> Result<Self, String> {
        let pair = |a: [C64; 2], b: [C64; 2]| {
            colour_inner_product(&[a[0], a[1], ZERO], &GG_COLOUR_GRAM, &[b[0], b[1], ZERO]) * 2.
        };
        let mut hv = [ZERO; 3];
        for h in &born.helicities {
            hv[0] += pair(h.amplitudes, h.amplitudes);
            hv[1] += pair(h.amplitudes, h.internal_mass_insertion);
            hv[2] += pair(h.amplitudes, [h.light_quark_current, -h.light_quark_current]);
        }
        let mut cdr = [[ZERO; 3]; 3];
        cdr[0] = hv;
        for h in evanescent_spin_states(born.phase_space_point())? {
            let v = [
                pair(h.amplitudes, h.amplitudes),
                pair(h.amplitudes, h.internal_mass_insertion),
                pair(h.amplitudes, [h.light_current, -h.light_current]),
            ];
            for (k, w) in h.weights.iter().enumerate() {
                for c in 0..3 {
                    cdr[k + 1][c] += v[c] * *w;
                }
            }
        }
        let exact = |v: Vec<C64>| Laurent { last: EXACT, ..Laurent::new(0, v) };
        Ok(Self {
            hv_bb: exact(vec![hv[0]]),
            hv_b_db: exact(vec![hv[1]]),
            hv_b_j: Some(exact(vec![hv[2]])),
            cdr_bb: exact(cdr.iter().map(|r| r[0]).collect()),
            cdr_b_db: exact(cdr.iter().map(|r| r[1]).collect()),
            cdr_b_j: Some(exact(cdr.iter().map(|r| r[2]).collect())),
        })
    }
}

/// Uncertainty of a linear output from independent input sources.
///
/// Each source is one independently quoted error (one published coefficient
/// with its error, at one ε order). Its *signed complex response* is the
/// output change when that coefficient moves by its full error, with every
/// use of the source (several input slots, several ε orders after a scale
/// shift) applied together. Since the sources are independent, the
/// worst case over any signs and magnitudes within the errors is
///
///   bound_q = Σ_sources |response_q|      for every Laurent coefficient q.
///
/// `same_sign` is |Σ_sources response_q|, the old estimate obtained by moving
/// every source by +1σ at once; with signed responses it can cancel and is
/// *not* a bound. `dominant` names the largest contributor per order.
#[derive(Clone, Debug, Serialize)]
pub struct IndependentSourceBound {
    pub from: i32,
    pub to: i32,
    pub sources: usize,
    pub bound: Vec<f64>,
    pub same_sign: Vec<f64>,
    pub dominant: Vec<Option<String>>,
    /// |response| of the dominant source.
    pub dominant_size: Vec<f64>,
}

/// One independent source and its signed response on the output.
#[derive(Clone, Debug)]
pub struct SourceResponse {
    pub label: String,
    pub response: Laurent,
}

impl IndependentSourceBound {
    /// Fails when a response is unknown at an order inside `from..=to`.
    pub fn new(responses: &[SourceResponse], from: i32, to: i32) -> Result<Self, String> {
        let n = (to - from + 1).max(0) as usize;
        let mut bound = vec![0.; n];
        let mut sum = vec![ZERO; n];
        let mut best = vec![(0_f64, None::<String>); n];
        for r in responses {
            for (i, q) in (from..=to).enumerate() {
                let v = r
                    .response
                    .at(q)
                    .ok_or_else(|| format!("response of {} unknown at ε^{q}", r.label))?;
                let m = v.norm_squared().sqrt();
                bound[i] += m;
                sum[i] += v;
                if m > best[i].0 {
                    best[i] = (m, Some(r.label.clone()));
                }
            }
        }
        Ok(Self {
            from,
            to,
            sources: responses.len(),
            bound,
            same_sign: sum.iter().map(|z| z.norm_squared().sqrt()).collect(),
            dominant_size: best.iter().map(|b| b.0).collect(),
            dominant: best.into_iter().map(|b| b.1).collect(),
        })
    }

    pub fn at(&self, q: i32) -> f64 {
        usize::try_from(q - self.from).ok().and_then(|i| self.bound.get(i)).copied().unwrap_or(0.)
    }

    /// Realized |Σ sᵢ responseᵢ| over `trials` sign vectors sᵢ=±1 and as
    /// many uniform sᵢ∈[−1,1] (deterministic xorshift generator).
    pub fn stress(&self, responses: &[SourceResponse], trials: usize, seed: u64) -> StressResult {
        let mut state = seed | 1;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let mut realized = vec![0_f64; self.bound.len()];
        for t in 0..2 * trials {
            let w: Vec<f64> = responses
                .iter()
                .map(|_| {
                    let u = next();
                    if t < trials {
                        if u & 1 == 0 { 1. } else { -1. }
                    } else {
                        (u >> 11) as f64 / (1u64 << 53) as f64 * 2. - 1.
                    }
                })
                .collect();
            for (i, q) in (self.from..=self.to).enumerate() {
                let z = responses
                    .iter()
                    .zip(&w)
                    .fold(ZERO, |acc, (r, s)| acc + r.response.at(q).unwrap_or(ZERO) * *s);
                realized[i] = realized[i].max(z.norm_squared().sqrt());
            }
        }
        let ratio = |a: f64, b: f64| if b > 0. { a / b } else if a > 0. { f64::INFINITY } else { 0. };
        StressResult {
            trials: 2 * trials,
            over_bound: realized.iter().zip(&self.bound).map(|(a, b)| ratio(*a, *b)).collect(),
            over_same_sign: realized.iter().zip(&self.same_sign).map(|(a, b)| ratio(*a, *b)).collect(),
            realized,
        }
    }
}

/// Largest realized deviation in a stress run, per Laurent coefficient.
#[derive(Clone, Debug, Serialize)]
pub struct StressResult {
    pub trials: usize,
    pub realized: Vec<f64>,
    /// ≤ 1 for a valid bound.
    pub over_bound: Vec<f64>,
    /// > 1 where the same-sign estimate underestimates.
    pub over_same_sign: Vec<f64>,
}

/// Native loop factor 1/(16π²) for unit couplings.
pub const NATIVE_LOOP: f64 = LOOP_FACTOR;
/// γ_E, exported for scale conversions of stripped published inputs.
pub const EULER_GAMMA: f64 = EULER;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::two_loop_ir::{LightUvCounterterms, LightUvInsertions, MixedUvCounterterms};
    use crate::{amplitude::QqBorn, kinematics::PhaseSpacePoint};

    fn point() -> PhaseSpacePoint {
        PhaseSpacePoint::new(
            [
                [250., 0., 0., 250.],
                [250., 0., 0., -250.],
                [175.234269769833389, -4.43322667665581527, -23.7759465758058113, 9.44511341512341573],
                [181.811355022263882, -35.1209105970476330, -0.0825822378343623598, 42.2964967111916081],
                [142.954375207902785, 39.5541372737034393, 23.8585288136401701, -51.7416101263150097],
            ],
            173.3,
            125.,
        )
        .unwrap()
    }

    fn complex(l: &Laurent, lo: i32, hi: i32) -> Vec<C64> {
        l.window(lo, hi).into_iter().map(|v| v.expect("known")).collect()
    }

    fn close(a: C64, b: C64, scale: f64) {
        assert!((a - b).norm_squared().sqrt() <= 1e-12 * scale, "{a:?} vs {b:?}");
    }

    #[test]
    fn laurent_depth_tracks_the_least_known_input() {
        let a = Laurent::real(-1, &[1., 2., 3.]); // through ε¹
        let b = Laurent::real(-2, &[1., 1., 1., 1.]); // through ε¹
        let c = a.mul(&b);
        assert_eq!(c.lowest, -3);
        // ε⁰ would need a's ε² coefficient against b's ε⁻²: min(1 − 2, 1 − 1).
        assert_eq!(c.last, -1);
        assert_eq!(c.at(-3), Some(C64::new(1., 0.)));
        assert_eq!(c.at(-1), Some(C64::new(1. + 2. + 3., 0.)));
        assert_eq!(c.at(0), None);
        let pole = Laurent::exact(-1, &[2.]);
        assert_eq!(pole.mul(&b).last, 0);
        assert!(Laurent::zero().mul(&b).is_exact_zero());
    }

    #[test]
    fn light_monomial_reproduces_the_published_quark_counterterm() {
        // Same inputs as LightUvCounterterms, which closes Agarwal et al.
        let p = point();
        let born = QqBorn::from_point(&p).unwrap();
        for mu2 in [1., 173.3f64.powi(2), 4e5] {
            let nonfermion = [C64::new(0.3, -0.1), C64::new(-1.2, 0.4), C64::new(2.5, 0.7), C64::new(-0.6, 1.1)];
            let old = LightUvCounterterms::new(173.3, mu2).unwrap();
            let input = LightUvInsertions::qqbar_cdr(&born, mu2, nonfermion).unwrap();
            let expected = old.addition(&input);
            let scheme = TwoLoopUvScheme::new(Channel::Qqbar, 173.3, mu2).unwrap();
            let proj = UvProjection {
                born: Some(Laurent::new(0, input.born.to_vec())),
                born_mass: Some(Laurent::new(0, input.born_internal_mass.to_vec())),
                born_second_mass: None,
                one_loop: [
                    Some(Laurent::new(-2, nonfermion.to_vec())),
                    Some(Laurent::new(-2, input.light_bare.to_vec())),
                    None,
                ],
                one_loop_mass: [None, Some(Laurent::new(-2, input.light_bare_internal_mass.to_vec())), None],
            };
            let out = scheme.addition(&proj, 1.);
            let light = out.iter().find(|m| m.monomial == Monomial::Light).unwrap();
            let total = light.total.as_ref().expect("complete n_l counterterm");
            let scale = born.spin_colour_sum * 1e3;
            for (got, want) in complex(total, -4, 0).iter().zip(expected) {
                close(*got, want, scale);
            }
        }
    }

    #[test]
    fn mixed_monomial_reproduces_the_bubble_counterterm_in_both_channels() {
        for channel in [Channel::Qqbar, Channel::Gg] {
            for mu2 in [1., 30032.89, 2e6] {
                let scheme = TwoLoopUvScheme::new(channel, 173.3, mu2).unwrap();
                let born = [C64::new(1.3, 0.), C64::new(0.2, 0.), C64::new(-0.1, 0.)];
                let light = [C64::new(0.1, 0.2), C64::new(-0.4, 0.3), C64::new(1.1, -0.2), C64::new(0.5, 0.5)];
                let heavy = [C64::new(0.0, 0.), C64::new(0.7, -0.1), C64::new(-0.3, 0.9), C64::new(0.2, 0.4)];
                let old = MixedUvCounterterms::new(channel, 173.3, mu2).unwrap().addition(&born, &light, &heavy);
                let proj = UvProjection {
                    born: Some(Laurent::new(0, born.to_vec())),
                    one_loop: [None, Some(Laurent::new(-2, light.to_vec())), Some(Laurent::new(-2, heavy.to_vec()))],
                    ..Default::default()
                };
                let out = scheme.addition(&proj, 1.);
                let lh = out.iter().find(|m| m.monomial == Monomial::LightHeavy).unwrap();
                let total = lh.total.as_ref().unwrap();
                for (got, want) in complex(total, -4, 0).iter().zip(old) {
                    close(*got, want, 10.);
                }
            }
        }
    }

    #[test]
    fn quadratic_monomials_have_the_geometric_coupling_structure() {
        let scheme = TwoLoopUvScheme::new(Channel::Gg, 1., 1.).unwrap();
        // gg: Z¹_h = 0, so n_h² is z_h M¹_h only; qq has 2 z_h M¹_h + z_h² B.
        let unit = Laurent::exact(0, &[1.]);
        let pole_free = Laurent::exact(0, &[1.]);
        let proj = UvProjection {
            born: Some(unit.clone()),
            one_loop: [None, Some(pole_free.clone()), Some(pole_free.clone())],
            ..Default::default()
        };
        let gg = scheme.addition(&proj, 1.);
        let hh = gg.iter().find(|m| m.monomial == Monomial::HeavySquared).unwrap();
        // Z²_hh = z_h² (coupling) − z_h² (coupling × gluon residue) = 0.
        let c = hh.term(Kind::BornTwoLoopConstant).value.as_ref().unwrap();
        for v in c.window(-2, 0) {
            assert!(v.unwrap().norm_squared() < 1e-28);
        }
        let ll = gg.iter().find(|m| m.monomial == Monomial::LightSquared).unwrap();
        // 2 z_l M + z_l² B with z_l = 2/(3ε): ε⁻² 4/9, ε⁻¹ 4/3.
        let t = ll.total.as_ref().unwrap();
        close(t.at(-2).unwrap(), C64::new(4. / 9., 0.), 1.);
        close(t.at(-1).unwrap(), C64::new(4. / 3., 0.), 1.);
        let qq = TwoLoopUvScheme::new(Channel::Qqbar, 1., 1.).unwrap().addition(&proj, 1.);
        let hh = qq.iter().find(|m| m.monomial == Monomial::HeavySquared).unwrap();
        // μ=m: z_h = (2/3)(1/ε + π²ε/12 + …).
        let t = hh.total.as_ref().unwrap();
        close(t.at(-2).unwrap(), C64::new(4. / 9., 0.), 1.);
        close(t.at(-1).unwrap(), C64::new(4. / 3., 0.), 1.);
        close(t.at(0).unwrap(), C64::new(2. * 4. / 9. * PI * PI / 12., 0.), 1.);
    }

    #[test]
    fn structural_zeros_accept_missing_process_inputs() {
        let missing = UvProjection::default();
        let scheme = TwoLoopUvScheme::new(Channel::Gg, 173.3, 1.).unwrap();
        let terms = scheme.addition(&missing, 1.);
        let check_absent = |term: &KindTerm| {
            assert!(term.absent && term.missing.is_empty());
            assert!(term.value.as_ref().unwrap().is_exact_zero());
        };
        for record in &terms {
            match record.monomial {
                Monomial::Heavy => {
                    check_absent(record.term(Kind::BornMassTimesOneLoopFactor));
                    assert!(record.term(Kind::OneLoopCouplingAndField).value.is_none());
                }
                Monomial::HeavySquared | Monomial::LightHeavy => check_absent(record.term(Kind::BornTwoLoopConstant)),
                _ => {}
            }
        }
        let no_cf = ColourFactors { cf: 0., ..SU3 };
        for channel in [Channel::Gg, Channel::Qqbar] {
            let s = TwoLoopUvScheme::with_colour(channel, 173.3, 1., no_cf).unwrap();
            for record in s.addition(&missing, 1.) {
                for kind in [Kind::BornMassTimesOneLoopFactor, Kind::OneLoopMassInsertion,
                             Kind::BornMassTwoLoop, Kind::BornSecondMassDerivative] {
                    check_absent(record.term(kind));
                }
            }
        }
        // A zero coefficient in a truncated series gives no information on its tail.
        let truncated = Laurent::real(0, &[0.]);
        assert_eq!(truncated.add(&truncated).at(1), None);
    }

    #[test]
    fn only_process_inputs_remain_missing() {
        let full = UvProjection {
            born: Some(Laurent::exact(0, &[1.])),
            born_mass: Some(Laurent::exact(0, &[1.])),
            born_second_mass: Some(Laurent::exact(0, &[1.])),
            one_loop: [0, 1, 2].map(|_| Some(Laurent::exact(-2, &[1.]))),
            one_loop_mass: [0, 1, 2].map(|_| Some(Laurent::exact(-2, &[1.]))),
        };
        let qq = TwoLoopUvScheme::new(Channel::Qqbar, 1., 1.).unwrap().addition(&full, 1.);
        assert!(qq.iter().all(|m| m.total.is_some()), "qq constants complete");
        // The closed-top gluon residue closes the last gg constant: every gg
        // monomial is complete, for SU(3) and a custom colour, at any scale.
        let custom = ColourFactors { cf: 0.7, ca: 2.3, tf: 0.4 };
        for (colour, mt, mu2) in [(SU3, 1., 1.), (SU3, 173.3, 1.), (custom, 2.5, 40.)] {
            let gg = TwoLoopUvScheme::with_colour(Channel::Gg, mt, mu2, colour).unwrap().addition(&full, 1.);
            for m in &gg {
                assert!(m.total.is_some() && m.missing.is_empty(), "{:?}: {:?}", m.monomial, m.missing);
            }
            // Z²B at n_h is the residue slot plus the release's other n_h parts.
            let s = TwoLoopUvScheme::with_colour(Channel::Gg, mt, mu2, colour).unwrap();
            let slot = ClosedTopGluonResidue::new(colour, mt, mu2, RESIDUE_LAST).unwrap().slot;
            assert_eq!(s.two_loop_constant(0, Monomial::Heavy).unwrap().coefficients, slot.coefficients);
            let heavy = gg.iter().find(|m| m.monomial == Monomial::Heavy).unwrap();
            let z2b = heavy.term(Kind::BornTwoLoopConstant).value.clone().unwrap();
            let z2 = s.z2(Monomial::Heavy).unwrap();
            assert_eq!(z2.last, 0, "Z² at n_h is limited by the published ε⁰ constants");
            for p in -2..=0 {
                assert!((z2b.at(p).unwrap() - z2.at(p).unwrap()).norm_squared() < 1e-24);
            }
        }
        // q q̄ never uses the gluon residue: its n_h external slot is Z_q.
        let qs = TwoLoopUvScheme::new(Channel::Qqbar, 1., 1.).unwrap();
        let p = PublishedTwoLoopConstants::new(0.);
        assert_eq!(qs.two_loop_constant(0, Monomial::Heavy).unwrap().coefficients, p.zq_nh.scale_real(4. * CF * TF).coefficients);
        // Without D M¹ the total is withheld but other kinds survive.
        for (slot, m) in [(1, Monomial::Light), (0, Monomial::Gauge), (2, Monomial::Heavy)] {
            let mut partial = full.clone();
            partial.one_loop_mass[slot] = None;
            let out = TwoLoopUvScheme::new(Channel::Qqbar, 1., 1.).unwrap().addition(&partial, 1.);
            let a = out.iter().find(|x| x.monomial == m).unwrap();
            assert!(a.total.is_none());
            assert!(a.term(Kind::OneLoopCouplingAndField).value.is_some());
            assert!(a.term(Kind::OneLoopMassInsertion).value.is_none());
        }
    }

    /// Paper-normalized one-loop constants written out independently of the
    /// scheme constructor: δ_ZQ⁽¹⁾ = δ_Zm⁽¹⁾ and δ_ζ⁽¹⁾ through ε², eqs. (43)–(45).
    fn paper_one_loop(l: f64) -> (Laurent, Laurent) {
        let p2 = PI * PI;
        let d1 = Laurent::real(
            -1,
            &[
                -1.5,
                -2. - 1.5 * l,
                -4. - 2. * l - 0.75 * l * l - p2 / 8.,
                -8. - 4. * l - l * l - 0.25 * l.powi(3) - p2 / 6. - p2 / 8. * l + 0.5 * ZETA_3,
            ],
        );
        let zeta1 = Laurent::real(
            0,
            &[2. / 3. * l, l * l / 3. + p2 / 18., l.powi(3) / 9. + p2 / 18. * l - 2. / 9. * ZETA_3],
        );
        (d1, zeta1)
    }

    fn random_series(seed: &mut u64, lowest: i32, n: usize) -> Laurent {
        let mut next = || {
            *seed ^= *seed << 13;
            *seed ^= *seed >> 7;
            *seed ^= *seed << 17;
            (*seed >> 11) as f64 / (1u64 << 53) as f64 * 2. - 1.
        };
        Laurent::new(lowest, (0..n).map(|_| C64::new(next(), next())).collect())
    }

    #[test]
    fn fermionic_monomials_reproduce_the_published_counterterm_formulas() {
        // Agarwal et al. eqs. (48)–(50), coefficient by coefficient, against
        // the general map with SU(3) colour, for random complex inputs.
        for (l, seed) in [(0.0, 7_u64), (2.2, 11), (-1.3, 19)] {
            let mut seed = seed;
            let (d1, z1) = paper_one_loop(l);
            let p = PublishedTwoLoopConstants::new(l);
            let a_nf = Laurent::exact(-1, &[2. / 3.]);
            let a_ca = Laurent::exact(-1, &[-11. / 6.]);
            let a_ca_nf = Laurent::exact(-2, &[-22. / 9., 5. / 6.]);
            let a_cf_nf = Laurent::exact(-1, &[0.5]);
            let a_nf2 = Laurent::exact(-2, &[4. / 9.]);
            let zeta_nh = Laurent::real(0, &[4. / 9. * TF * l * l]);
            let born = Laurent { last: EXACT, ..random_series(&mut seed, 0, 2) };
            let born_mass = Laurent { last: EXACT, ..random_series(&mut seed, 0, 2) };
            let [b_cf, b_ca, b_d, b_l, b_h, b_lm, b_hm] = [0; 7].map(|_| random_series(&mut seed, -2, 4));
            let w_d = 5. / 12.;
            // Native inputs: M¹ = 2 × (paper one-loop), per unit flavour.
            let gauge = b_cf.scale_real(2. * CF).add(&b_ca.scale_real(2. * CA)).add(&b_d.scale_real(2. * w_d));
            let proj = UvProjection {
                born: Some(born.clone()),
                born_mass: Some(born_mass.clone()),
                born_second_mass: Some(Laurent::zero()),
                one_loop: [Some(gauge), Some(b_l.scale_real(2. * TF)), Some(b_h.scale_real(2. * TF))],
                one_loop_mass: [Some(Laurent::zero()), Some(b_lm.scale_real(2. * TF)), Some(b_hm.scale_real(2. * TF))],
            };
            let out = TwoLoopUvScheme::with_colour(Channel::Qqbar, 1., l.exp(), SU3).unwrap().addition(&proj, 1.);
            let get = |m| out.iter().find(|x| x.monomial == m).unwrap().total.clone().unwrap();
            let d2 = d1.scale_real(2.); // δZQ⁽¹⁾ + δZm⁽¹⁾
            // eq. (49)
            let l_cf = p.z_top_nl.add(&p.zm_nl).add(&a_cf_nf).add(&d2.mul(&a_nf)).mul(&born)
                .add(&a_nf.mul(&d1).add(&p.zm_nl).mul(&born_mass))
                .add(&a_nf.scale_real(2.).mul(&b_cf)).add(&d2.mul(&b_l)).add(&d1.mul(&b_lm));
            let l_ca = a_ca_nf.mul(&born).add(&a_nf.scale_real(2.).mul(&b_ca)).add(&a_ca.scale_real(2.).mul(&b_l));
            let l_d = a_nf.scale_real(2.).mul(&b_d);
            let light = l_cf.scale_real(CF * TF).add(&l_ca.scale_real(CA * TF)).add(&l_d.scale_real(w_d * TF)).scale_real(4.);
            // eq. (50)
            let s1 = a_nf.add(&z1);
            let h_cf = p.zq_nh.add(&p.z_top_nh).add(&p.zm_nh).add(&a_cf_nf)
                .add(&a_nf.add(&z1.scale_real(2.)).mul(&d2)).add(&p.zeta_cf).mul(&born)
                .add(&a_nf.mul(&d1).add(&p.zm_nh).add(&z1.mul(&d1).scale_real(2.)).mul(&born_mass))
                .add(&s1.scale_real(2.).mul(&b_cf)).add(&d2.mul(&b_h)).add(&d1.mul(&b_hm));
            let h_ca = a_ca_nf.add(&p.zeta_ca).add(&a_ca.mul(&z1).scale_real(2.)).mul(&born)
                .add(&s1.scale_real(2.).mul(&b_ca)).add(&a_ca.scale_real(2.).mul(&b_h));
            let h_d = s1.scale_real(2.).mul(&b_d);
            let heavy = h_cf.scale_real(CF * TF).add(&h_ca.scale_real(CA * TF)).add(&h_d.scale_real(w_d * TF)).scale_real(4.);
            // eq. (48), per unit multiplicity (T_F² n_l n_h has the factor 2).
            let ll = a_nf2.mul(&born).add(&a_nf.scale_real(2.).mul(&b_l)).scale_real(4. * TF * TF);
            let lh = a_nf2.add(&a_nf.mul(&z1)).scale_real(2.).mul(&born)
                .add(&s1.scale_real(2.).mul(&b_l)).add(&a_nf.scale_real(2.).mul(&b_h)).scale_real(4. * TF * TF);
            let hh = a_nf2.add(&a_nf.mul(&z1).scale_real(2.)).mul(&born).scale_real(4. * TF * TF)
                .add(&zeta_nh.mul(&born).scale_real(4. * TF))
                .add(&s1.scale_real(2.).mul(&b_h).scale_real(4. * TF * TF));
            for (m, want) in [
                (Monomial::Light, light),
                (Monomial::Heavy, heavy),
                (Monomial::LightSquared, ll),
                (Monomial::LightHeavy, lh),
                (Monomial::HeavySquared, hh),
            ] {
                let got = get(m);
                for q in -4..=0 {
                    close(got.at(q).unwrap(), want.at(q).unwrap(), 1e3);
                }
            }
        }
    }

    #[test]
    fn pole_mass_control_reproduces_gray_broadhurst_grafe_schilcher() {
        // m̄(M)/M = Z_m^OS/Z_m^MS at ε→0 in α^(n_l+1)(M). Z.Phys. C48 (1990) 673:
        // M/m̄(m̄) = 1 + (4/3)x + (13.4434 − 1.0414 n_l)x², x = αs/π, hence
        // m̄(M)/M = 1 − (4/3)x − (13.4434 + 8/9 − 1.0414 n_l)x².
        let p = PublishedTwoLoopConstants::new(0.);
        let (d1, _) = paper_one_loop(0.);
        let o1 = d1.scale_real(2. * CF);
        let o2 = |nl: f64| {
            p.zm_cf.scale_real(CF).add(&p.zm_ca.scale_real(CA)).add(&p.zm_nh.scale_real(TF))
                .add(&p.zm_nl.scale_real(TF * nl)).scale_real(4. * CF)
        };
        let s1 = Laurent::exact(-1, &[-3. * CF]);
        for nl in [0., 5.] {
            let nf = nl + 1.;
            // MS-bar Z_m at a²: pure poles (standard; e.g. Tarasov 1982).
            let s2 = Laurent::exact(
                -2,
                &[
                    CF * (4.5 * CF + 5.5 * CA - 2. * TF * nf),
                    -CF * (0.75 * CF + 97. / 12. * CA - 5. / 3. * TF * nf),
                ],
            );
            let r = o2(nl).add(&s1.mul(&o1).scale_real(-1.)).add(&s1.mul(&s1)).add(&s2.scale_real(-1.));
            for q in [-2, -1] {
                assert!(r.at(q).unwrap().norm_squared().sqrt() < 1e-12, "pole {q}: {:?}", r.at(q));
            }
            let z1 = o1.add(&s1.scale_real(-1.)).at(0).unwrap().re / 4.;
            let z2 = r.at(0).unwrap().re / 16.;
            assert!((z1 + 4. / 3.).abs() < 1e-14);
            let gray = -(13.4434 + 8. / 9. - 1.0414 * nl);
            assert!((z2 - gray).abs() < 6e-5 * (1. + nl), "nl={nl}: {z2} vs {gray}");
        }
    }

    #[test]
    fn decoupling_control_reproduces_the_on_shell_matching() {
        // Invert α^(n_l+1) = α^(n_l)(1 + a ζ¹ + a² ζ²) at ε⁰; Chetyrkin, Kniehl,
        // Steinhauser (on-shell mass): α^(n_l)/α^(n_l+1) = 1 − xL/6
        // + x²(−7/24 − 19L/24 + L²/36), x = α^(n_l+1)/π.
        for l in [-1.5, 0., 0.8, 3.] {
            let p = PublishedTwoLoopConstants::new(l);
            let (_, z1) = paper_one_loop(l);
            let a1 = 2. * TF * z1.at(0).unwrap().re; // a-units
            let a2 = 4. * TF * (CF * p.zeta_cf.at(0).unwrap().re + CA * p.zeta_ca.at(0).unwrap().re + 4. / 9. * TF * l * l);
            // y = a^(n_l): a_nf = y + a1 y² + a2 y³ ⇒ y = a(1 − a1 a + (2a1² − a2)a²)
            // In x = 4a: c1 = −a1/4, c2 = (2a1² − a2)/16.
            assert!((-a1 / 4. + l / 6.).abs() < 1e-14);
            let c2 = (2. * a1 * a1 - a2) / 16.;
            assert!((c2 - (-7. / 24. - 19. / 24. * l + l * l / 36.)).abs() < 1e-13, "L={l}");
        }
    }

    #[test]
    fn published_scale_dependence_is_renormalization_group_consistent() {
        // Bare Z^OS is μ-independent: with d a/d ln μ² = −ε a − β0 a²,
        // ∂_l c_k = 2 c_{k−1} + β0 z1_k for the a² coefficient c (α^(n_l+1)).
        let (nl, h) = (3., 1e-3);
        let beta0 = 11. / 3. * CA - 4. / 3. * TF * (nl + 1.);
        let at = |l: f64| {
            let p = PublishedTwoLoopConstants::new(l);
            let (d1, _) = paper_one_loop(l);
            let mix = |cf: &Laurent, ca: &Laurent, nh: &Laurent, nlx: &Laurent| {
                cf.scale_real(CF).add(&ca.scale_real(CA)).add(&nh.scale_real(TF)).add(&nlx.scale_real(TF * nl)).scale_real(4. * CF)
            };
            [
                (mix(&p.zm_cf, &p.zm_ca, &p.zm_nh, &p.zm_nl), d1.scale_real(2. * CF)),
                (mix(&p.z_top_cf, &p.z_top_ca, &p.z_top_nh, &p.z_top_nl), d1.scale_real(2. * CF)),
                (p.zq_nh.scale_real(4. * CF * TF), Laurent::zero()),
            ]
        };
        for l in [-0.7, 0.4, 2.5] {
            let (lo, mid, hi) = (at(l - h), at(l), at(l + h));
            for i in 0..3 {
                for k in [-1, 0] {
                    let d = (hi[i].0.at(k).unwrap().re - lo[i].0.at(k).unwrap().re) / (2. * h);
                    let want = 2. * mid[i].0.at(k - 1).unwrap().re + beta0 * mid[i].1.at(k).unwrap_or(ZERO).re;
                    assert!((d - want).abs() < 1e-7 * (1. + want.abs()), "factor {i} ε^{k} l={l}: {d} vs {want}");
                }
            }
        }
    }

    #[test]
    fn independent_source_bound_survives_sign_stress_and_a_cancellation_mutation() {
        // Real map, q q̄ n_l monomial; sources perturb published-like one-loop
        // coefficients (gauge and light slots) at ε⁻²..ε¹ after a scale shift.
        let scheme = TwoLoopUvScheme::new(Channel::Qqbar, 1., 7.3).unwrap();
        let shift = 0.9_f64;
        let unit = |k: usize, size: f64| {
            let mut v = vec![0.; 4];
            v[k] = size;
            // multiply by e^{ε shift}: mixes orders with signed weights
            let mut e = vec![1.; 4];
            for i in 1..4 {
                e[i] = e[i - 1] * shift / i as f64;
            }
            let w: Vec<f64> = (0..4).map(|i| (0..=i).map(|j| v[i - j] * e[j]).sum()).collect();
            Laurent::real(-2, &w)
        };
        let response = |p: &UvProjection| {
            let out = scheme.addition(p, 1.);
            out.iter().find(|m| m.monomial == Monomial::Light).unwrap().total.clone().unwrap()
        };
        let mut sources = Vec::new();
        for (slot, sizes) in [(0usize, [3e-3_f64, -2e-3, 5e-3, 1e-3]), (1, [0., 4e-3, -6e-3, 2e-3])] {
            for (k, size) in sizes.iter().enumerate() {
                let mut p = UvProjection::zeros();
                p.one_loop[slot] = Some(unit(k, size.abs()));
                sources.push(SourceResponse { label: format!("slot{slot} ε^{}", k as i32 - 2), response: response(&p) });
            }
        }
        // Linearity of the map: the sum of responses is the response of the sum.
        let mut all = UvProjection::zeros();
        all.one_loop[0] = Some((0..4).fold(Laurent::zero(), |s, k| s.add(&unit(k, [3e-3, 2e-3, 5e-3, 1e-3][k]))));
        all.one_loop[1] = Some((0..4).fold(Laurent::zero(), |s, k| s.add(&unit(k, [0., 4e-3, 6e-3, 2e-3][k]))));
        let total = response(&all);
        let summed = sources.iter().fold(Laurent::zero(), |s, r| s.add(&r.response));
        for q in -3..=0 {
            close(total.at(q).unwrap(), summed.at(q).unwrap(), 1.);
        }
        let b = IndependentSourceBound::new(&sources, -3, 0).unwrap();
        let st = b.stress(&sources, 4000, 0x9e37_79b9_7f4a_7c15);
        assert!(st.over_bound.iter().all(|r| *r <= 1. + 1e-12), "{:?}", st.over_bound);
        // Some sign vector beats the all-positive perturbation at some order.
        assert!(st.over_same_sign.iter().any(|r| *r > 1.), "{:?}", st.over_same_sign);
        // Cancellation mutation: a second, independent source with the
        // opposite response. All-positive perturbation sees nothing.
        let mut mutated = sources[..1].to_vec();
        mutated.push(SourceResponse { label: "mirror".into(), response: sources[0].response.scale_real(-1.) });
        let m = IndependentSourceBound::new(&mutated, -3, 0).unwrap();
        let st = m.stress(&mutated, 200, 3);
        for i in 0..m.bound.len() {
            assert!(m.same_sign[i] < 1e-15 * m.bound[i].max(1e-300) + 1e-300);
            assert!((st.realized[i] - m.bound[i]).abs() <= 1e-12 * m.bound[i], "(+,−) attains the bound");
            assert!(st.over_bound[i] <= 1. + 1e-12);
        }
        // Grouping: one source used in two slots is a single source; its uses
        // add coherently. Splitting them can only overstate the bound.
        let mut p = UvProjection::zeros();
        p.one_loop[0] = Some(unit(2, 1e-3));
        p.one_loop[1] = Some(unit(2, -1e-3));
        let grouped = IndependentSourceBound::new(&[SourceResponse { label: "g".into(), response: response(&p) }], -3, 0).unwrap();
        let (mut a, mut c) = (UvProjection::zeros(), UvProjection::zeros());
        a.one_loop[0] = p.one_loop[0].clone();
        c.one_loop[1] = p.one_loop[1].clone();
        let split = IndependentSourceBound::new(
            &[SourceResponse { label: "a".into(), response: response(&a) }, SourceResponse { label: "c".into(), response: response(&c) }],
            -3,
            0,
        )
        .unwrap();
        for i in 0..4 {
            assert!(grouped.bound[i] <= split.bound[i] * (1. + 1e-12));
        }
    }

    #[test]
    fn analytic_light_factors_have_the_expected_poles_and_signs() {
        let (p, w) = massless_one_loop_factors(4., 1.).unwrap();
        // P = −(4/3)T_F (1/ε + 5/3 − ln(s/μ²) + iπ) + O(ε)
        close(p.at(-1).unwrap(), C64::new(-2. / 3., 0.), 1.);
        close(p.at(0).unwrap(), C64::new(-2. / 3. * (5. / 3. - 4f64.ln()), -2. / 3. * PI), 1.);
        // W is UV finite: −(2/3)T_F at ε⁰.
        assert_eq!(w.lowest, 0);
        close(w.at(0).unwrap(), C64::new(-1. / 3., 0.), 1.);
        assert_eq!(p.last, 3);
    }
}
