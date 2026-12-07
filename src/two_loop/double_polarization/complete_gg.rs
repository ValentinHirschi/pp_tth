//! Complete mixed light–top coefficient in the two ordered gluon colours.
use super::*;
use crate::{
    families::ScalarSector,
    master_bank::{BankPoint, SectorCatalog},
    two_loop::closed_higgs_three_gluon::{ClosedHiggsMixed, ClosedHiggsParents, MixedDepth},
    virtual_amplitude::check_scalar_point,
};
use closed_higgs::GgClosedHiggsCompton;
use std::collections::BTreeSet;
use symbolica_amflow::{LaurentExpansion, Precision};

#[derive(Debug, Clone, Copy, Serialize)]
pub struct GgMixedTerm {
    /// Ordered coefficients of TaTb, TbTa and δabδij in GeV⁻¹.
    pub ordered: [C64; 3],
    /// Unaveraged 2⟨Born|M⟩ in GeV⁻².
    pub interference: C64,
}
impl GgMixedTerm {
    fn new(tree: [C64; 3], symmetric: C64, commutator: C64) -> Self {
        let ordered = [symmetric + commutator, symmetric - commutator, ZERO];
        Self {
            ordered,
            interference: colour_inner_product(&tree, &GG_COLOUR_GRAM, &ordered) * 2.,
        }
    }
}
#[derive(Debug, Serialize)]
pub struct GgMixedHelicity {
    pub helicities: [i8; 4],
    /// One closed top, independent of the number of light flavours.
    pub heavy_one_loop_finite: GgMixedTerm,
    pub heavy_one_loop_epsilon_one: Option<GgMixedTerm>,
    pub bare_single: GgMixedTerm,
    pub bare_finite: Option<GgMixedTerm>,
    pub uv_renormalized_single: GgMixedTerm,
    pub uv_renormalized_finite: Option<GgMixedTerm>,
    pub hard_finite: GgMixedTerm,
}
#[derive(Debug, Clone, Copy, Serialize)]
pub struct GgMixedSpinSum {
    pub heavy_one_loop_finite: C64,
    pub heavy_one_loop_epsilon_one: Option<C64>,
    pub bare_single: C64,
    pub bare_finite: Option<C64>,
    pub uv_renormalized_single: C64,
    pub uv_renormalized_finite: Option<C64>,
    pub hard_finite: C64,
}
#[derive(Debug, Serialize)]
pub struct GgMixedFermions {
    pub n_light: u32,
    pub mu_squared: f64,
    pub helicities: [GgMixedHelicity; 16],
    pub spin_colour_sum: GgMixedSpinSum,
    /// ε¹ CDR−HV spin-overlap corrections of the finite one-loop amplitudes,
    /// in the same 2⟨Born|M₁⟩ convention and per one fermion flavour.
    pub evanescent: GgMixedEvanescent,
    /// Absolute errors on the signed HV spin sums. Individual class bounds
    /// preserve shared scalar cells across helicities. The triangle inequality
    /// combines open-H, symmetric closed-H and commutator closed-H responses.
    pub spin_sum_scalar_error: GgMixedScalarError,
    cdr_scalar_error_without_closed_commutator_evanescent: GgMixedScalarError,
}
#[derive(Debug, Clone, Copy, Serialize)]
pub struct GgMixedEvanescent {
    pub open_higgs_heavy: C64,
    pub symmetric_closed_higgs_heavy: C64,
    pub light: C64,
}
impl GgMixedFermions {
    /// Convert the signed spin sum through finite from HV to CDR with the
    /// ε¹ external-spin overlap of the one-loop 20-parent closed-H commutator.
    /// This input must correspond to the same point and its unit heavy flavour.
    /// Each higher mixed pole vanishes, so only the simple pole contributes.
    pub fn cdr_spin_sum(
        &self,
        closed_higgs_commutator_evanescent: C64,
    ) -> Result<GgMixedSpinSum, String> {
        if !finite(&closed_higgs_commutator_evanescent) {
            return Err("nonfinite closed-H commutator external-spin correction".into());
        }
        let mut result = self.spin_colour_sum;
        let h = self.evanescent.open_higgs_heavy
            + self.evanescent.symmetric_closed_higgs_heavy
            + closed_higgs_commutator_evanescent;
        let residue = f64::from(self.n_light) * LOOP * 4. / 3.;
        result.heavy_one_loop_epsilon_one = result.heavy_one_loop_epsilon_one.map(|v| v + h);
        result.bare_finite = result
            .bare_finite
            .map(|v| v - (h + self.evanescent.light) * residue);
        result.uv_renormalized_finite = result.uv_renormalized_finite.map(|v| v + h * residue);
        Ok(result)
    }
    /// Propagate the absolute scalar uncertainty of the one-loop closed-H
    /// commutator ε¹ external-spin overlap alongside all common-bank errors.
    pub fn cdr_scalar_error(
        &self,
        commutator_evanescent_error: f64,
    ) -> Result<GgMixedScalarError, String> {
        if !commutator_evanescent_error.is_finite() || commutator_evanescent_error < 0. {
            return Err("invalid external-spin scalar uncertainty".into());
        }
        let mut limits = self.cdr_scalar_error_without_closed_commutator_evanescent;
        let increment = f64::from(self.n_light) * LOOP * 4. / 3. * commutator_evanescent_error;
        limits.bare_finite = limits.bare_finite.map(|e| e + increment);
        limits.uv_renormalized_finite = limits.uv_renormalized_finite.map(|e| e + increment);
        Ok(limits)
    }
}
#[derive(Debug, Clone, Copy, Serialize)]
pub struct GgMixedScalarError {
    pub bare_single: f64,
    pub bare_finite: Option<f64>,
    pub uv_renormalized_single: f64,
    pub uv_renormalized_finite: Option<f64>,
    pub hard_finite: f64,
}

/// Combine native signed colour coefficients of the disjoint open-H and
/// closed-H diagrams. The eight closed-H Compton parents have both colour
/// projections. The independent singlet vanishes throughout this sector.
pub(super) fn assemble(
    born: &GgBorn,
    open: &GgOpenLineMixedFermions,
    sym: &GgClosedHiggsCompton,
    comm: &ClosedHiggsMixed,
    n_light: u32,
) -> Result<GgMixedFermions, String> {
    if open.n_light != n_light || sym.n_light != n_light {
        return Err("mismatched representative light-flavour multiplicity".into());
    }
    let count = f64::from(n_light);
    let currents = born.closed_higgs_compton_currents()?;
    let j = born.cdr_commutator_interference()?[1];
    let symmetric_spin = born.closed_higgs_compton_evanescent()?[0];
    let [w1, w2] = sym.one_loop_heavy_weights_per_beam[1];
    let evanescent = GgMixedEvanescent {
        open_higgs_heavy: j * open.one_loop_heavy_open_weight[1],
        symmetric_closed_higgs_heavy: symmetric_spin[0] * w1 + symmetric_spin[1] * w2,
        light: j * (-2. * LOOP / 3.),
    };
    if comm
        .helicities
        .iter()
        .zip(&born.helicities)
        .any(|(v, b)| v.helicities != b.helicities)
    {
        return Err("closed-top gluon helicities mismatch".into());
    }
    let helicities = array::from_fn(|i| {
        let x = &comm.helicities[i];
        let tree = &born.helicities[i];
        let b = [tree.amplitudes[0], tree.amplitudes[1], ZERO];
        let term = |s: C64, a: C64, c: C64| GgMixedTerm::new(b, s, a + c * count);
        let h = sym.one_loop_heavy_weights_per_beam[1];
        let h1 = sym.one_loop_heavy_weights_per_beam[2];
        GgMixedHelicity {
            helicities: tree.helicities,
            heavy_one_loop_finite: GgMixedTerm::new(
                b,
                h[0] * currents[i][0] + h[1] * currents[i][1],
                open.one_loop_heavy_open_weight[1] * tree.light_quark_current + x.one_loop_finite,
            ),
            heavy_one_loop_epsilon_one: x.one_loop_epsilon_one.map(|v| {
                GgMixedTerm::new(
                    b,
                    h1[0] * currents[i][0] + h1[1] * currents[i][1],
                    open.one_loop_heavy_open_weight[2] * tree.light_quark_current + v,
                )
            }),
            bare_single: term(
                sym.helicities[i].bare_amplitudes[3][0],
                open.helicities[i].bare_amplitudes[3][0],
                x.bare_single,
            ),
            bare_finite: x.bare_finite.map(|v| {
                term(
                    sym.helicities[i].bare_amplitudes[4][0],
                    open.helicities[i].bare_amplitudes[4][0],
                    v,
                )
            }),
            uv_renormalized_single: term(
                sym.uv_renormalized.helicity_amplitudes[i][3],
                open.uv_renormalized.helicity_amplitudes[i][3],
                x.renormalized_single,
            ),
            uv_renormalized_finite: x.renormalized_finite.map(|v| {
                term(
                    sym.uv_renormalized.helicity_amplitudes[i][4],
                    open.uv_renormalized.helicity_amplitudes[i][4],
                    v,
                )
            }),
            hard_finite: term(
                sym.hard_ms.helicity_amplitudes[i][4],
                open.hard_ms.helicity_amplitudes[i][4],
                x.hard_finite,
            ),
        }
    });
    let sum = |f: fn(&GgMixedHelicity) -> GgMixedTerm| {
        helicities.iter().fold(ZERO, |v, h| v + f(h).interference)
    };
    let optional = |f: fn(&GgMixedHelicity) -> Option<GgMixedTerm>| {
        helicities
            .iter()
            .try_fold(ZERO, |v, h| Some(v + f(h)?.interference))
    };
    let mut cm_single = 0.;
    let mut cm_finite = Some(0.);
    let mut cm_hard = 0.;
    for (b, err) in born.helicities.iter().zip(&comm.scalar_errors) {
        let [x, y] = b.amplitudes;
        let overlap = colour_inner_product(
            &[x, y, ZERO],
            &GG_COLOUR_GRAM,
            &[C64::new(1., 0.), C64::new(-1., 0.), ZERO],
        )
        .norm_squared()
        .sqrt()
            * 2.
            * count;
        cm_single += overlap * err.bare_or_renormalized_single;
        cm_hard += overlap * err.hard_finite;
        cm_finite = cm_finite
            .zip(err.bare_or_renormalized_finite)
            .map(|(a, b)| a + overlap * b);
    }
    let bounds = |cdr: bool| {
        let sum = |a: &ScalarErrorBounds, b: &ScalarErrorBounds, j: usize| {
            if cdr {
                a.cdr_interference[j] + b.cdr_interference[j]
            } else {
                a.hv_interference[j] + b.hv_interference[j]
            }
        };
        let bare = |j| sum(&open.bare_scalar_abs_errors, &sym.bare_scalar_abs_errors, j);
        let uv = |j| {
            sum(
                &open.uv_renormalized.scalar_abs_errors,
                &sym.uv_renormalized.scalar_abs_errors,
                j,
            )
        };
        let hard = sum(
            &open.hard_ms.scalar_abs_errors,
            &sym.hard_ms.scalar_abs_errors,
            4,
        );
        GgMixedScalarError {
            bare_single: bare(3) + cm_single,
            bare_finite: cm_finite.map(|e| e + bare(4)),
            uv_renormalized_single: uv(3) + cm_single,
            uv_renormalized_finite: cm_finite.map(|e| e + uv(4)),
            hard_finite: hard + cm_hard,
        }
    };
    Ok(GgMixedFermions {
        n_light,
        mu_squared: comm.mu_squared,
        evanescent,
        spin_sum_scalar_error: bounds(false),
        cdr_scalar_error_without_closed_commutator_evanescent: bounds(true),
        spin_colour_sum: GgMixedSpinSum {
            heavy_one_loop_finite: sum(|h| h.heavy_one_loop_finite),
            bare_single: sum(|h| h.bare_single),
            heavy_one_loop_epsilon_one: optional(|h| h.heavy_one_loop_epsilon_one),
            bare_finite: optional(|h| h.bare_finite),
            uv_renormalized_single: sum(|h| h.uv_renormalized_single),
            uv_renormalized_finite: optional(|h| h.uv_renormalized_finite),
            hard_finite: sum(|h| h.hard_finite),
        },
        helicities,
    })
}

impl MixedFermionProjection {
    /// Evaluate all 50 mixed diagrams per representative light quark at a
    /// single event and scale. Both gluon colour orders use the same scalar
    /// bank, with raw iπ^(D/2) normalization and dimensionless top mass one.
    /// HardFinite requires each consumed scalar through ε⁰. AllFinite also
    /// consumes ε¹ and supplies bare and five-flavour UV finite coefficients.
    /// In both modes all poles above the simple vanish. Minimal hard has no
    /// poles and its finite spin sum also equals the CDR hard spin sum.
    pub fn gg_complete(
        &self,
        born: &GgBorn,
        at: &BankPoint,
        keys: &[ScalarSector],
        scalars: &[LaurentExpansion],
        parents: &ClosedHiggsParents,
        mu_squared: f64,
        n_light: u32,
        depth: MixedDepth,
    ) -> Result<GgMixedFermions, String> {
        check_scalar_point(born.phase_space_point(), at)?;
        if keys.len() != scalars.len() || keys.iter().collect::<BTreeSet<_>>().len() != keys.len() {
            return Err(
                "mixed gg requires one raw Laurent expansion for each unique ordered scalar".into(),
            );
        }
        let open_keys = gg_open_line_master_keys();
        let compton = gg_closed_higgs_compton_master_keys();
        let mut required: BTreeSet<_> = open_keys.into_iter().chain(compton.clone()).collect();
        if !keys.contains(&compton[4]) || !keys.contains(&compton[6]) {
            required.extend(
                SectorCatalog::equal_mass_triangle_identity()
                    .into_iter()
                    .map(|(k, _)| k),
            );
        }
        let highest = if depth == MixedDepth::AllFinite { 1 } else { 0 };
        let precision = Precision::decimal(30).map_err(|e| e.to_string())?;
        let zero = precision.zero();
        let mut values = Vec::new();
        let mut errors = Vec::new();
        for power in -2..=2 {
            let mut value = Vec::with_capacity(keys.len());
            let mut error = Vec::with_capacity(keys.len());
            for (key, series) in keys.iter().zip(scalars) {
                if required.contains(key) && power <= highest {
                    value.push(
                        series
                            .coefficients
                            .get(&power)
                            .ok_or_else(|| format!("missing mixed master {key:?} at ε^{power}"))?
                            .clone(),
                    );
                    error.push(
                        series
                            .comparison_errors
                            .get(&power)
                            .ok_or_else(|| {
                                format!("missing mixed scalar uncertainty at ε^{power}")
                            })?
                            .clone(),
                    );
                } else {
                    // Polynomial representatives of a truncated Laurent series
                    // can set higher terms to zero. Products contributing to
                    // this depth are independent of those terms after sewing.
                    value.push(zero.clone());
                    error.push(zero.re.clone());
                }
            }
            values.push(value);
            errors.push(error);
        }
        let bank = OrderedFermionMasters {
            point: at,
            order: keys,
            coefficients: &values,
            absolute_errors: &errors,
        };
        let (l, o) = bank.gg_open_line_masters()?;
        let (ls, s) = bank.gg_closed_higgs_compton_masters()?;
        let open = self.gg_open_line(born, &l, &o, mu_squared, n_light)?;
        let symmetric = self.gg_closed_higgs_symmetric(born, &ls, &s, mu_squared, n_light)?;
        let comm = parents.evaluate_mixed(
            born.phase_space_point(),
            at,
            keys,
            scalars,
            mu_squared,
            depth,
        )?;
        assemble(born, &open, &symmetric, &comm, n_light)
    }
}
