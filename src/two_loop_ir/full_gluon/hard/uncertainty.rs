use super::super::{GAMMA_PRIME, SoftMatrix};
use super::{C64, GgBorn, PhaseSpacePoint, ZERO, dot, size};
use crate::{two_loop_ir::REMOVE_LOOP_FACTOR, virtual_amplitude::FullVirtual};
use serde::Serialize;
use std::array;

#[derive(Clone, Copy, Default, Serialize)]
pub struct GluonPoleUncertainty {
    pub master_abs_error: f64,
    pub projection_roundoff_estimate: f64,
    pub numerator_roundoff_sensitivity: f64,
}

impl GluonPoleUncertainty {
    fn plus(self, x: Self) -> Self {
        Self {
            master_abs_error: self.master_abs_error + x.master_abs_error,
            projection_roundoff_estimate: self.projection_roundoff_estimate
                + x.projection_roundoff_estimate,
            numerator_roundoff_sensitivity: self.numerator_roundoff_sensitivity
                + x.numerator_roundoff_sensitivity,
        }
    }
}

#[derive(Serialize)]
pub struct GluonUncertainties {
    pub by_helicity: [GluonPoleUncertainty; 16],
    pub spin_sum: GluonPoleUncertainty,
}

#[derive(Serialize)]
pub struct NativeGluonHardDiagnostics {
    pub scalar_source: String,
    pub master_verified_digits: u32,
    pub one_loop_numerator_holdout_max_scaled_error: f64,
    pub double: GluonUncertainties,
    pub single_finite_colour_mixing: GluonUncertainties,
    pub single_positive_order: Option<GluonUncertainties>,
    pub hv_single: Option<GluonUncertainties>,
    pub interpretation: &'static str,
}

/// |2<B|(Γ₀/2) e_k>| for the three ordered colours: weight of an error of H¹[0] in the simple pole.
pub(in super::super) fn mixing_weights(soft: &SoftMatrix, [a, b]: [C64; 2]) -> [f64; 3] {
    array::from_fn(|k| {
        let mut basis = [ZERO; 3];
        basis[k] = C64::new(1., 0.);
        size(dot(&[a, b, ZERO], &soft.gamma0(basis))) / 2.
    })
}

pub(super) fn evaluate(
    p: &PhaseSpacePoint,
    m: &FullVirtual,
) -> Result<NativeGluonHardDiagnostics, String> {
    let soft = SoftMatrix::new(p, m.mu_squared)?;
    let born = GgBorn::from_point(p)?;
    let zero = m
        .epsilon_powers
        .iter()
        .position(|&i| i == 0)
        .ok_or("missing finite gg hard colour errors")?;
    let one = m.epsilon_powers.iter().position(|&i| i == 1);
    let last = one.map_or(zero, |j| j.max(zero));
    let valid = |row: &[f64]| {
        row.get(..=last)
            .is_some_and(|series| series.iter().all(|e| e.is_finite() && *e >= 0.))
    };
    if m.helicities.len() != 16
        || !valid(&m.master_abs_error)
        || !valid(&m.projection_roundoff_estimate)
        || !valid(&m.numerator_roundoff_sensitivity)
        || m.helicities.iter().any(|h| {
            !valid(&h.master_abs_error)
                || !valid(&h.projection_roundoff_estimate)
                || !valid(&h.numerator_roundoff_sensitivity)
        })
    {
        return Err("incomplete or nonfinite native gluon hard uncertainty".into());
    }
    let v = (GAMMA_PRIME / 4.).abs() * REMOVE_LOOP_FACTOR;
    let projected = |j: usize| -> GluonUncertainties {
        let by_helicity = array::from_fn(|i| {
            let h = &m.helicities[i];
            GluonPoleUncertainty {
                master_abs_error: v * h.master_abs_error[j],
                projection_roundoff_estimate: v * h.projection_roundoff_estimate[j],
                numerator_roundoff_sensitivity: v * h.numerator_roundoff_sensitivity[j],
            }
        });
        // The unmodified spin-sum projection retains its coherent shared-scalar weights.
        let spin_sum = GluonPoleUncertainty {
            master_abs_error: v * m.master_abs_error[j],
            projection_roundoff_estimate: v * m.projection_roundoff_estimate[j],
            numerator_roundoff_sensitivity: v * m.numerator_roundoff_sensitivity[j],
        };
        GluonUncertainties {
            by_helicity,
            spin_sum,
        }
    };
    let mut finite = [GluonPoleUncertainty::default(); 16];
    for ((tree, h), out) in born.helicities.iter().zip(&m.helicities).zip(&mut finite) {
        let weights = mixing_weights(&soft, tree.amplitudes).map(|w| w * REMOVE_LOOP_FACTOR);
        let propagate = |e: &[Vec<f64>]| -> Result<f64, String> {
            let row = e
                .get(zero)
                .filter(|r| r.len() == 3 && r.iter().all(|u| u.is_finite() && *u >= 0.))
                .ok_or("missing or nonfinite native ordered-colour uncertainty")?;
            Ok(row.iter().zip(weights).map(|(u, w)| u * w).sum())
        };
        *out = GluonPoleUncertainty {
            master_abs_error: propagate(&h.colour_master_abs_error)?,
            projection_roundoff_estimate: propagate(&h.colour_projection_roundoff_estimate)?,
            numerator_roundoff_sensitivity: propagate(&h.colour_numerator_roundoff_sensitivity)?,
        };
    }
    let mix = GluonUncertainties {
        by_helicity: finite,
        spin_sum: finite
            .into_iter()
            .fold(GluonPoleUncertainty::default(), GluonPoleUncertainty::plus),
    };
    let pos = one.map(projected);
    let single = pos.as_ref().map(|e| GluonUncertainties {
        by_helicity: array::from_fn(|i| mix.by_helicity[i].plus(e.by_helicity[i])),
        spin_sum: mix.spin_sum.plus(e.spin_sum),
    });
    Ok(NativeGluonHardDiagnostics {
        scalar_source: m.diagnostics.master_source.clone(),
        master_verified_digits: m.diagnostics.master_verified_digits,
        one_loop_numerator_holdout_max_scaled_error: m
            .diagnostics
            .numerator_holdout_max_scaled_error,
        double: projected(zero),
        single_finite_colour_mixing: mix,
        single_positive_order: pos,
        hv_single: single,
        interpretation: "Native scalar uncertainties use shared-master weights for each original projection. The Γ0 H1[0]/2 bound sums the absolute ordered-colour and helicity errors; the total HV single also sums the two Laurent contributions. The scalar-input bound assumes the source's reported errors. Roundoff estimates and fitted-numerator sensitivities are diagnostics. A caller-supplied inclusive CDR epsilon^1 hard projection has its own uncertainty.",
    })
}
