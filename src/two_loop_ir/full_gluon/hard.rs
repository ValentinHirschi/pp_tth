use super::{C64, GgBorn, PhaseSpacePoint, Vector, ZERO, dot};
use crate::{calculator::FullVirtualResult, families::Channel, virtual_amplitude::FullVirtual};
use serde::Deserialize;
use std::array;
mod uncertainty;
pub(super) use uncertainty::mixing_weights;
pub use uncertainty::{GluonPoleUncertainty, GluonUncertainties, NativeGluonHardDiagnostics};

/// User-supplied one-loop data in the native minimal five-flavour hard
/// scheme, with the factor a=αs/(4π) stripped. Each spin row belongs to the
/// supplied event and scale. Use ordered colour and the native helicity phases.
#[derive(Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum SuppliedGluonHard {
    FiniteInterference {
        finite: Box<[C64; 16]>,
    },
    ColourAmplitudes {
        finite: Box<[GluonColourVector; 16]>,
        epsilon_one: Option<Box<[GluonColourVector; 16]>>,
    },
    /// Per helicity, supply 2 B_i* H_j before the colour Gram contraction.
    ColourBilinears {
        finite: Box<[[GluonColourVector; 2]; 16]>,
        epsilon_one: Option<Box<[[GluonColourVector; 2]; 16]>>,
    },
}
use super::GluonColourVector;

impl SuppliedGluonHard {
    pub fn bind(&self, p: &PhaseSpacePoint, mu_squared: f64) -> Result<ProjectedGluonHard, String> {
        match self {
            Self::FiniteInterference { finite } => ProjectedGluonHard::new(p, mu_squared, **finite),
            Self::ColourAmplitudes {
                finite,
                epsilon_one,
            } => ProjectedGluonHard::from_colours(
                p,
                mu_squared,
                **finite,
                epsilon_one.as_deref().copied(),
            ),
            Self::ColourBilinears {
                finite,
                epsilon_one,
            } => {
                let born = GgBorn::from_point(p)?;
                let finite = aligned_colours(&born, finite)?;
                let positive = epsilon_one
                    .as_deref()
                    .map(|rows| aligned_colours(&born, rows))
                    .transpose()?;
                let mut hard =
                    ProjectedGluonHard::from_born_colours(p, mu_squared, &born, finite, positive)?;
                hard.source = "supplied phase-invariant 5F MS-bar hard colour bilinears, alpha_s/(4pi) stripped";
                Ok(hard)
            }
        }
    }
}

pub(super) struct HardColours {
    pub finite: [Vector; 16],
    pub epsilon_one: Option<[Vector; 16]>,
}

/// Complete five-light/one-top one-loop hard input in the minimal IR scheme.
/// Strip αs/(4π) and use the MS-bar loop measure. Complex interferences are
/// 2⟨M⁰|H¹⟩ with no initial averages; rows follow native GgBorn helicities.
pub struct ProjectedGluonHard {
    mu_squared: f64,
    mt: f64,
    mh: f64,
    momenta: [[f64; 4]; 5],
    pub(super) finite: [C64; 16],
    pub(super) colours: Option<HardColours>,
    pub(super) cdr_epsilon_one: Option<C64>,
    pub(super) source: &'static str,
}

fn finite(z: &C64) -> bool {
    z.re.is_finite() && z.im.is_finite()
}
fn size(v: C64) -> f64 {
    v.re.hypot(v.im)
}

fn aligned_colours(
    born: &GgBorn,
    bilinears: &[[GluonColourVector; 2]; 16],
) -> Result<[Vector; 16], String> {
    let mut result = [[ZERO; 3]; 16];
    for (i, (h, products)) in born.helicities.iter().zip(bilinears).enumerate() {
        let b = h.amplitudes;
        let ref_row = usize::from(size(b[1]) > size(b[0]));
        if size(b[ref_row]) == 0. {
            return Err(format!(
                "helicity {i} has zero Born amplitudes in both colour orders; its hard colour vector requires a direct amplitude"
            ));
        }
        for j in 0..3 {
            let values = [products[0][j], products[1][j]];
            if !values.iter().all(finite) {
                return Err(format!(
                    "nonfinite Born–hard colour bilinear for helicity {i}, colour {j}"
                ));
            }
            let h_j = values[ref_row] / (b[ref_row].conj() * 2.);
            let other = 1 - ref_row;
            let residual = b[other].conj() * h_j * 2. - values[other];
            let scale = size(values[0]).max(size(values[1]));
            if !finite(&h_j) || !finite(&residual) || size(residual) > 1e-8 * scale {
                return Err(format!(
                    "the two Born–hard bilinears disagree for helicity {i}, colour {j} in the supplied event and ordered colour basis"
                ));
            }
            result[i][j] = h_j;
        }
    }
    Ok(result)
}

impl ProjectedGluonHard {
    /// An interference-only finite input suffices for both double poles.
    pub fn new(p: &PhaseSpacePoint, mu_squared: f64, rows: [C64; 16]) -> Result<Self, String> {
        if !mu_squared.is_finite() || mu_squared <= 0. || !rows.iter().all(finite) {
            return Err("the complete gg one-loop finite input requires positive μ² and 16 finite signed projections".into());
        }
        Ok(Self {
            mu_squared,
            mt: p.top_mass(),
            mh: p.higgs_mass(),
            momenta: *p.momenta(),
            finite: rows,
            colours: None,
            cdr_epsilon_one: None,
            source: "supplied signed finite 5F MS-bar hard interferences, alpha_s/(4pi) stripped",
        })
    }

    /// H¹[0] and optionally H¹[+1] in ordered (TᵃTᵇ,TᵇTᵃ,δᵃᵇ1) colours,
    /// a=αs/(4π) stripped. Use the native external spinor/polarization phases.
    pub fn from_colours(
        p: &PhaseSpacePoint,
        mu_squared: f64,
        finite_colour: [Vector; 16],
        epsilon_one: Option<[Vector; 16]>,
    ) -> Result<Self, String> {
        Self::from_born_colours(
            p,
            mu_squared,
            &GgBorn::from_point(p)?,
            finite_colour,
            epsilon_one,
        )
    }

    fn from_born_colours(
        p: &PhaseSpacePoint,
        mu_squared: f64,
        born: &GgBorn,
        finite_colour: [Vector; 16],
        epsilon_one: Option<[Vector; 16]>,
    ) -> Result<Self, String> {
        if !finite_colour.iter().flatten().all(finite)
            || epsilon_one
                .as_ref()
                .is_some_and(|rows| !rows.iter().flatten().all(finite))
        {
            return Err("all supplied one-loop hard colour components must be finite".into());
        }
        let rows = array::from_fn(|i| {
            let [a, b] = born.helicities[i].amplitudes;
            dot(&[a, b, ZERO], &finite_colour[i])
        });
        let mut out = Self::new(p, mu_squared, rows)?;
        out.colours = Some(HardColours {
            finite: finite_colour,
            epsilon_one,
        });
        out.source = "supplied ordered 5F MS-bar hard colour amplitudes, alpha_s/(4pi) stripped";
        Ok(out)
    }

    /// Supply the inclusive ε¹ coefficient of the CDR spin-summed
    /// 2⟨B|H¹⟩, including positive-order hard and evanescent external states.
    /// With the finite HV colour amplitudes this determines the CDR simple pole.
    pub fn with_cdr_epsilon_one(mut self, value: C64) -> Result<Self, String> {
        if !finite(&value) || self.colours.is_none() {
            return Err("the CDR simple pole needs a finite CDR ε¹ projection and finite one-loop colour amplitudes".into());
        }
        self.cdr_epsilon_one = Some(value);
        Ok(self)
    }

    /// Reuse a normal native calculator result including its available ε¹
    /// rows. The source emits 1/(16π²) times the a-stripped amplitudes.
    pub fn from_full_virtual(
        p: &PhaseSpacePoint,
        full: &FullVirtualResult,
    ) -> Result<Self, String> {
        let k = p.invariants();
        if full.coupling_scheme != crate::calculator::FULL_VIRTUAL_COUPLING_SCHEME
            || k.coordinates() != full.invariants.coordinates()
            || k.higgs_mass_squared != full.invariants.higgs_mass_squared
            || k.signed_volume != full.invariants.signed_volume
        {
            return Err("the native gg hard input scale scheme or oriented event differs".into());
        }
        Self::from_amplitude(p, &full.amplitude)
    }

    /// Use an assembled VirtualProcess amplitude. The native Born and its
    /// complex projection are checked at every helicity and supplied order.
    pub fn from_amplitude(p: &PhaseSpacePoint, m: &FullVirtual) -> Result<Self, String> {
        if m.channel != Channel::Gg
            || m.n_light != 5
            || m.colour_basis != ["TaTb", "TbTa", "delta_ab"]
            || m.helicities.len() != 16
        {
            return Err("the full gg hard input requires the native five-flavour amplitude in the ordered three-colour basis".into());
        }
        let born = GgBorn::from_point(p)?;
        let extract = |i: usize| -> Result<[Vector; 16], String> {
            let mut result = [[ZERO; 3]; 16];
            for ((h, b), out) in m.helicities.iter().zip(&born.helicities).zip(&mut result) {
                let row: Vector = h
                    .hard_amplitudes
                    .get(i)
                    .ok_or("missing hard amplitude")?
                    .as_slice()
                    .try_into()
                    .map_err(|_| "three gg hard colour rows required")?;
                let signed = *h
                    .hard_interference
                    .get(i)
                    .ok_or("missing hard interference")?;
                let [a, c] = b.amplitudes;
                let check = dot(&[a, c, ZERO], &row);
                if b.helicities != h.helicities
                    || !h.born.is_finite()
                    || !finite(&signed)
                    || !finite(&check)
                    || (b.colour_sum - h.born).abs()
                        > 128. * f64::EPSILON * b.colour_sum.max(f64::MIN_POSITIVE)
                    || size(check - signed) > 2e-10 * (b.colour_sum + size(check) + size(signed))
                {
                    return Err("native gg hard rows and the supplied Born differ in spins, normalization or helicity phases".into());
                }
                *out = row.map(|z| z * super::super::REMOVE_LOOP_FACTOR);
            }
            Ok(result)
        };
        let finite = m
            .epsilon_powers
            .iter()
            .position(|&n| n == 0)
            .ok_or("the gg double pole needs the complete one-loop finite input")?;
        let positive = m
            .epsilon_powers
            .iter()
            .position(|&n| n == 1)
            .map(extract)
            .transpose()?;
        let mut out = Self::from_colours(p, m.mu_squared, extract(finite)?, positive)?;
        out.source = "native complete five-flavour one-loop gg hard colour amplitudes, converted to alpha_s/(4pi) expansion";
        Ok(out)
    }

    pub(super) fn check(&self, p: &PhaseSpacePoint, mu: f64) -> Result<(), String> {
        if self.mu_squared != mu
            || self.mt != p.top_mass()
            || self.mh != p.higgs_mass()
            || self.momenta != *p.momenta()
        {
            return Err("the complete gg one-loop hard input belongs to a different scale, mass or external spin frame".into());
        }
        Ok(())
    }
}

/// All-flavour poles using the normal calculator's native colour amplitudes,
/// including its scalar source and numerical precision diagnostics.
pub fn full_gluon_poles_from_virtual(
    p: &PhaseSpacePoint,
    full: &FullVirtualResult,
    cdr_hard_epsilon_one: Option<C64>,
) -> Result<super::FullGluonPoles, String> {
    let h = ProjectedGluonHard::from_full_virtual(p, full)?;
    finish_native(p, &full.amplitude, h, cdr_hard_epsilon_one)
}

/// Pole projection of a physically assembled native VirtualProcess result,
/// with propagation of the individual colour amplitudes' scalar errors.
pub fn full_gluon_poles_from_amplitude(
    p: &PhaseSpacePoint,
    m: &FullVirtual,
    cdr_hard_epsilon_one: Option<C64>,
) -> Result<super::FullGluonPoles, String> {
    let h = ProjectedGluonHard::from_amplitude(p, m)?;
    finish_native(p, m, h, cdr_hard_epsilon_one)
}

fn finish_native(
    p: &PhaseSpacePoint,
    m: &FullVirtual,
    mut h: ProjectedGluonHard,
    cdr_hard_epsilon_one: Option<C64>,
) -> Result<super::FullGluonPoles, String> {
    if let Some(cdr) = cdr_hard_epsilon_one {
        h = h.with_cdr_epsilon_one(cdr)?;
    }
    let mut out = super::full_gluon_poles(p, m.mu_squared, Some(&h))?;
    out.native_one_loop_source = Some(uncertainty::evaluate(p, m)?);
    Ok(out)
}

/// Evaluate a self-contained event with optional externally supplied hard amplitudes.
pub fn full_gluon_poles_with_input(
    p: &PhaseSpacePoint,
    mu_squared: f64,
    hard: Option<&SuppliedGluonHard>,
    cdr_hard_epsilon_one: Option<C64>,
) -> Result<super::FullGluonPoles, String> {
    let mut bound = hard.map(|h| h.bind(p, mu_squared)).transpose()?;
    if let Some(cdr) = cdr_hard_epsilon_one {
        bound = Some(
            bound
                .ok_or("CDR hard epsilon^1 needs finite one-loop colour amplitudes")?
                .with_cdr_epsilon_one(cdr)?,
        );
    }
    super::full_gluon_poles(p, mu_squared, bound.as_ref())
}
