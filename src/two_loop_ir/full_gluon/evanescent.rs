//! Inclusive external-state correction to the one-loop hard interference.
//! With n=D−4, the multiplicities of one extra polarization, equal extra
//! polarizations and unequal ordered extra polarizations are n, n and
//! n(n−1). Thus only finite evanescent hard amplitudes can change H¹[+1].
//! The scalar integrand sums these states before tensor integration, so
//! angular correlations with the extra components of the loop are retained.
//! In particular, the inclusive renormalized ε¹ interference still contains
//! 4 times the unequal-axis fixed-state single Born pole: the ε² part of
//! n(n−1) multiplies Γ₀B/(2ε). Subtract it to form the inclusive hard input.

use crate::{
    amplitude::{C64, GG_COLOUR_GRAM, colour_inner_product, evanescent_spin_states},
    contraction::{
        EvanescentColour, EvanescentGraphCheck, EvanescentProjector, MasterProjection,
        MasterValues, MissingTableRows, NumeratorAccuracy, PointReductionTable, RawAmplitude,
    },
    families::{Channel, Inventory, ScalarSector, generate_diagrams, route_diagram, tt_h_model},
    kinematics::PhaseSpacePoint,
    master_bank::{BankPoint, SectorCatalog},
    renormalization::{PoleOperator, TopCoupling, UvCounterterms},
    virtual_amplitude::{FullVirtual, check_scalar_point, project_supplied},
};
use feynkit_graph::FeynmanDiagram;
use serde::Serialize;
use std::{collections::BTreeSet, f64::consts::PI, time::Instant};
use symbolica_amflow::LaurentExpansion;

/// The complete labelled HEPKit gg one-loop catalogue. A subset is useful
/// for independently finite flavour projections; it shares the same scalar basis.
pub struct EvanescentProcess {
    graphs: Vec<FeynmanDiagram>,
    catalog: SectorCatalog,
}

pub struct EvanescentWeights<'a> {
    weights: MasterProjection<'a>,
    point: &'a PhaseSpacePoint,
    complete: bool,
    colour: EvanescentColour,
    massive_valuation_audit: Option<[f64; 2]>,
    held_out: Vec<EvanescentGraphCheck>,
    numerator_tolerance: f64,
    numerator_seconds: f64,
    reduction_seconds: f64,
}

impl EvanescentProcess {
    pub fn diagrams(&self) -> &[FeynmanDiagram] {
        &self.graphs
    }

    pub fn new() -> Result<Self, String> {
        let graphs = generate_diagrams(Channel::Gg, 1, tt_h_model()?)?.diagrams;
        if graphs.is_empty()
            || graphs
                .iter()
                .map(|g| g.name())
                .collect::<BTreeSet<_>>()
                .len()
                != graphs.len()
        {
            return Err(
                "the generated gg one-loop catalogue must have distinct labelled diagrams".into(),
            );
        }
        let routes = graphs
            .iter()
            .map(route_diagram)
            .collect::<Result<Vec<_>, _>>()?;
        let catalog = SectorCatalog::new(&Inventory::from_graphs(&routes));
        Ok(Self { graphs, catalog })
    }

    pub fn project<'a>(
        &'a self,
        point: &'a PhaseSpacePoint,
    ) -> Result<EvanescentWeights<'a>, String> {
        Self::project_catalogue(
            &self.graphs,
            &self.catalog,
            point,
            None,
            EvanescentColour::All,
            None,
        )
    }

    pub fn project_with_table<'a>(
        &'a self,
        point: &'a PhaseSpacePoint,
        table: &PointReductionTable,
    ) -> Result<EvanescentWeights<'a>, String> {
        Self::project_catalogue(
            &self.graphs,
            &self.catalog,
            point,
            None,
            EvanescentColour::All,
            Some(table),
        )
    }

    pub fn project_subset<'a>(
        &'a self,
        point: &'a PhaseSpacePoint,
        names: &[String],
        colour: EvanescentColour,
    ) -> Result<EvanescentWeights<'a>, String> {
        let selected: BTreeSet<_> = names.iter().map(String::as_str).collect();
        if selected.is_empty()
            || selected.len() != names.len()
            || selected
                .iter()
                .any(|s| !self.graphs.iter().any(|g| g.name() == *s))
        {
            return Err("the selected gg one-loop labels must be nonempty, unique and present in the catalogue".into());
        }
        Self::project_catalogue(
            &self.graphs,
            &self.catalog,
            point,
            Some(&selected),
            colour,
            None,
        )
    }

    pub(crate) fn project_catalogue<'a>(
        graphs: &[FeynmanDiagram],
        catalog: &'a SectorCatalog,
        point: &'a PhaseSpacePoint,
        selected: Option<&BTreeSet<&str>>,
        colour: EvanescentColour,
        table: Option<&PointReductionTable>,
    ) -> Result<EvanescentWeights<'a>, String> {
        if let Some(table) = table {
            table.check_channel(Channel::Gg)?;
        }
        let t = Instant::now();
        let external = EvanescentProjector::new(point, colour)?;
        let mut numerator_seconds = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let weights = MasterProjection::new(catalog, point, 3)?;
        let mut weights = match table {
            Some(rows) => weights.with_table(rows, MissingTableRows::Error)?,
            None => weights,
        };
        let mut massive_low_point = true;
        let mut held_out = Vec::new();
        let mut reduction_seconds = t.elapsed().as_secs_f64();
        for g in graphs
            .iter()
            .filter(|g| selected.is_none_or(|s| s.contains(g.name())))
        {
            let t = Instant::now();
            let (targets, check) = external
                .audited_graph(g)
                .map_err(|e| format!("{} joint-spin numerator: {e}", g.name()))?;
            held_out.push(check);
            numerator_seconds += t.elapsed().as_secs_f64();
            let t = Instant::now();
            let n = targets.family.propagators.len();
            massive_low_point &= n <= 4
                && targets
                    .family
                    .propagators
                    .iter()
                    .all(|p| p.mass == crate::families::Mass::Top)
                && targets.propagator_powers[..n].iter().all(|p| *p == 1);
            weights
                .add(&targets)
                .map_err(|e| format!("{} joint-spin reduction: {e}", g.name()))?;
            reduction_seconds += t.elapsed().as_secs_f64();
        }
        // At D_s=4 the CDR−HV Cartesian integrand vanishes for μ_perp²=0.
        // Every remaining monomial has either (D−4) or a positive μ_perp²
        // power. Integrating the latter gives (−ε)_k I_N^(D+2k).
        // For simple massive N≤4 the dimension-lowering denominator D+1−N
        // is nonzero at D=4, including all successive shifts. Thus the
        // ordinary scalar weights have an explicit ε even for UV-divergent
        // bubbles and tadpoles. A five-point recurrence can instead have 1/ε.
        let massive_valuation_audit = if massive_low_point {
            let (absolute, relative) = weights.massive_external_spin_valuation()?;
            Some([absolute, relative])
        } else {
            None
        };
        Ok(EvanescentWeights {
            weights,
            point,
            complete: selected.is_none(),
            colour,
            massive_valuation_audit,
            held_out,
            numerator_seconds,
            reduction_seconds,
            numerator_tolerance: 1e-8,
        })
    }
}

/// Local signed normalizations diagnose cancellations at held-out loop
/// momenta. The across-graph normalization compares absolute numerator
/// residuals at those dimensionless sites. Integrated uncertainties are
/// propagated separately by the master projection.
#[derive(Serialize)]
pub struct EvanescentNumeratorDiagnostics {
    pub worst_relative_to_signed_graph: EvanescentGraphCheck,
    pub worst_absolute_target_graph: EvanescentGraphCheck,
    pub largest_colour_term_sum: f64,
    pub absolute_target_difference_over_largest_colour_term_sum: f64,
}

impl EvanescentNumeratorDiagnostics {
    fn from_graphs(graphs: &[EvanescentGraphCheck]) -> Result<Self, String> {
        let max_by = |f: fn(&EvanescentGraphCheck) -> f64| {
            graphs
                .iter()
                .max_by(|a, b| f(a).total_cmp(&f(b)))
                .cloned()
                .ok_or("empty graph check")
        };
        let worst_relative_to_signed_graph = max_by(|g| g.maximum_relative_to_signed_reference)?;
        let worst_absolute_target_graph = max_by(|g| g.maximum_absolute_target_difference)?;
        let largest_colour_term_sum =
            max_by(|g| g.maximum_colour_term_sum)?.maximum_colour_term_sum;
        let absolute_target_difference_over_largest_colour_term_sum = worst_absolute_target_graph
            .maximum_absolute_target_difference
            / largest_colour_term_sum;
        Ok(Self {
            worst_relative_to_signed_graph,
            worst_absolute_target_graph,
            largest_colour_term_sum,
            absolute_target_difference_over_largest_colour_term_sum,
        })
    }
}

#[derive(Serialize)]
pub struct EvanescentBare {
    /// 2<B|M_bare>_CDR − 2<B|M_bare>_HV, α_s/(4π) stripped, in mass^-2.
    pub signed: [C64; 4],
    pub epsilon_powers: [i32; 4],
    /// Largest reconstructed term more singular than the one-loop double pole.
    pub max_spurious_pole: f64,
    /// For simple massive one- through four-point sectors: maximum absolute
    /// and fractional reduced-weight residual below the proven ε valuation.
    pub massive_valuation_audit: Option<[f64; 2]>,
    pub scalar_abs_error: [f64; 4],
    pub projection_roundoff_estimate: [f64; 4],
    pub numerator_roundoff_sensitivity: [f64; 4],
    pub numerator_accuracy: NumeratorAccuracy,
    pub numerator_absolute_holdouts: EvanescentNumeratorDiagnostics,
    pub numerator_seconds: f64,
    pub reduction_seconds: f64,
    pub colour: EvanescentColour,
    pub graphs: usize,
    pub master_count: usize,
    pub highest_master_power: i32,
    pub verified_scalar_digits: u32,
    pub source: String,
    pub mu_squared: f64,
}

#[derive(Serialize)]
pub struct EvanescentHard {
    pub bare: EvanescentBare,
    pub ultraviolet_shift: [C64; 4],
    pub minimal_ir_shift: [C64; 4],
    /// Only the ε¹ hard coefficient can be nonzero. Earlier coefficients
    /// are retained as signed checks of the spin density, UV and subtraction.
    pub hard_difference: [C64; 4],
    pub lower_hard_residual_over_born: f64,
    pub hv_hard_epsilon_one: C64,
    pub cdr_hard_epsilon_one: C64,
    /// Triangle-inequality propagation between the independently assembled
    /// HV and joint external-density projections of the same scalar source.
    pub cdr_hard_scalar_abs_error: f64,
    pub cdr_hard_projection_roundoff_estimate: f64,
    pub cdr_hard_numerator_roundoff_sensitivity: f64,
}

impl EvanescentHard {
    /// Combine Γ₀H¹[0]/2 and Γ₀′H¹[1]/4. Correlations between these
    /// distinct projections of the shared scalar vector are bounded by
    /// the triangle inequality. The numerator contribution is a sensitivity.
    pub fn single_uncertainty(
        &self,
        mixing: &super::GluonPoleUncertainty,
    ) -> super::GluonPoleUncertainty {
        let weight = (super::GAMMA_PRIME / 4.).abs();
        super::GluonPoleUncertainty {
            master_abs_error: mixing.master_abs_error + weight * self.cdr_hard_scalar_abs_error,
            projection_roundoff_estimate: mixing.projection_roundoff_estimate
                + weight * self.cdr_hard_projection_roundoff_estimate,
            numerator_roundoff_sensitivity: mixing.numerator_roundoff_sensitivity
                + weight * self.cdr_hard_numerator_roundoff_sensitivity,
        }
    }
}

impl EvanescentWeights<'_> {
    pub fn with_numerator_tolerance(mut self, tolerance: f64) -> Result<Self, String> {
        if !tolerance.is_finite() || tolerance <= 0. {
            return Err("the joint-spin numerator tolerance must be finite and positive".into());
        }
        self.numerator_tolerance = tolerance;
        Ok(self)
    }
    pub fn master_order(&self) -> &[ScalarSector] {
        &self.weights.masters
    }
    pub fn highest_master_power(&self) -> i32 {
        self.weights
            .first_weight_power()
            .map_or(-2, |order| (1 - order).max(-2))
    }

    /// Per-column depth for the inclusive ε¹ coefficient. Numerical
    /// cancellations retain their observed coefficients in this audit.
    pub fn required_master_orders(&self) -> Vec<Option<i32>> {
        (0..self.weights.masters.len())
            .map(|j| self.weights.first_power_for_master(j).map(|p| 1 - p))
            .collect()
    }

    /// Integrate only the chosen labelled diagrams. No UV or IR terms are
    /// implicitly assigned to a user-selected subset.
    pub fn bare_supplied(
        &self,
        at: &BankPoint,
        order: &[ScalarSector],
        series: &[LaurentExpansion],
        source: &str,
        mu_squared: f64,
    ) -> Result<EvanescentBare, String> {
        check_scalar_point(self.point, at)?;
        let (first, scale) = self.scale(mu_squared)?;
        let (raw, digits) =
            project_supplied(&self.weights, order, series, source, first, 1, &scale)?;
        self.finish_bare(raw, digits, source, mu_squared)
    }

    /// Reuse the native normal-transport solution, including its scalar errors.
    pub fn bare_from_solution(
        &self,
        at: &BankPoint,
        order: &[ScalarSector],
        values: &impl MasterValues,
        source: &str,
        mu_squared: f64,
    ) -> Result<EvanescentBare, String> {
        check_scalar_point(self.point, at)?;
        if source.is_empty() {
            return Err("the scalar solution needs its source description".into());
        }
        let (first, scale) = self.scale(mu_squared)?;
        let raw = self
            .weights
            .project_scaled(order, values, -2, first, 1, &scale)?;
        self.finish_bare(raw, values.verified_digits(), source, mu_squared)
    }

    fn scale(&self, mu_squared: f64) -> Result<(i32, Vec<f64>), String> {
        if !mu_squared.is_finite() || mu_squared <= 0. {
            return Err("the renormalization scale squared must be finite and positive".into());
        }
        let mt = self.point.top_mass();
        let first = -2 + self.weights.first_weight_power().unwrap_or(0).min(0);
        let log = 0.577_215_664_901_532_9 + mu_squared.ln() - 2. * mt.ln();
        // Relative phase of the native HEPKit graph and the analytic tree;
        // two powers of mt convert the joint dimensionless interference.
        let mut scale = vec![-1. / (mt * mt)];
        for i in 1..=(1 - first) as usize {
            scale.push(scale[i - 1] * log / (i as f64));
        }
        Ok((first, scale))
    }

    fn finish_bare(
        &self,
        raw: RawAmplitude,
        digits: u32,
        source: &str,
        mu_squared: f64,
    ) -> Result<EvanescentBare, String> {
        let slot = |i: usize| (-2 + i as i32 - raw.first) as usize;
        Ok(EvanescentBare {
            signed: std::array::from_fn(|i| raw.coefficients[slot(i)][0][0]),
            epsilon_powers: [-2, -1, 0, 1],
            massive_valuation_audit: self.massive_valuation_audit,
            max_spurious_pole: raw.coefficients[..slot(0)]
                .iter()
                .map(|v| v[0][0].re.hypot(v[0][0].im))
                .fold(0., f64::max),
            scalar_abs_error: std::array::from_fn(|i| raw.scalar_abs_error[slot(i)][0][0]),
            projection_roundoff_estimate: std::array::from_fn(|i| {
                raw.projection_roundoff_estimate[slot(i)][0][0]
            }),
            numerator_roundoff_sensitivity: std::array::from_fn(|i| {
                raw.numerator_roundoff_sensitivity[slot(i)][0][0]
            }),
            numerator_accuracy: self.weights.numerator_accuracy(self.numerator_tolerance)?,
            numerator_absolute_holdouts: EvanescentNumeratorDiagnostics::from_graphs(
                &self.held_out,
            )?,
            numerator_seconds: self.numerator_seconds,
            reduction_seconds: self.reduction_seconds,
            colour: self.colour,
            graphs: self.weights.graphs,
            master_count: self.master_order().len(),
            highest_master_power: self.highest_master_power(),
            verified_scalar_digits: digits,
            source: source.into(),
            mu_squared,
        })
    }

    /// Complete inclusive five-flavour MS hard input for the CDR simple
    /// pole. Reuse the four-dimensional hard amplitude at the same event.
    pub fn hard_supplied(
        &self,
        at: &BankPoint,
        order: &[ScalarSector],
        series: &[LaurentExpansion],
        source: &str,
        hv: &FullVirtual,
    ) -> Result<EvanescentHard, String> {
        let bare = self.bare_supplied(at, order, series, source, hv.mu_squared)?;
        self.finish_hard(bare, hv)
    }

    /// Assemble the same native external correction and first-order hard
    /// input with the normal calculator's RustFlow solution.
    pub fn hard_from_solution(
        &self,
        at: &BankPoint,
        order: &[ScalarSector],
        values: &impl MasterValues,
        source: &str,
        hv: &FullVirtual,
    ) -> Result<EvanescentHard, String> {
        let bare = self.bare_from_solution(at, order, values, source, hv.mu_squared)?;
        self.finish_hard(bare, hv)
    }

    fn finish_hard(
        &self,
        bare: EvanescentBare,
        hv: &FullVirtual,
    ) -> Result<EvanescentHard, String> {
        if !self.complete {
            return Err("the inclusive hard correction requires the complete gg graph set".into());
        }
        super::ProjectedGluonHard::from_amplitude(self.point, hv)?;
        let i = hv
            .epsilon_powers
            .iter()
            .position(|p| *p == 1)
            .ok_or("the four-dimensional hard amplitude must include epsilon^1")?;
        if hv
            .hard_interference
            .get(i)
            .is_none_or(|v| !v.re.is_finite() || !v.im.is_finite())
            || [
                &hv.master_abs_error,
                &hv.projection_roundoff_estimate,
                &hv.numerator_roundoff_sensitivity,
            ]
            .iter()
            .any(|v| v.get(i).is_none_or(|x| !x.is_finite() || *x < 0.))
        {
            return Err("the HV epsilon^1 hard interference needs a signed finite value and its numerical errors".into());
        }
        let norm = 16. * PI * PI;
        let mu_squared = hv.mu_squared;
        let EvanescentCounterterms {
            ultraviolet_shift,
            minimal_ir_shift,
        } = external_counterterms(self.point, mu_squared)?;
        let hard_difference =
            std::array::from_fn(|i| bare.signed[i] + ultraviolet_shift[i] - minimal_ir_shift[i]);
        let hv_hard_epsilon_one = hv.hard_interference[i] * norm;
        let lower_hard_residual_over_born = hard_difference[..3]
            .iter()
            .map(|z| z.re.hypot(z.im))
            .fold(0., f64::max)
            / hv.born;
        let cdr_hard_scalar_abs_error = norm * hv.master_abs_error[i] + bare.scalar_abs_error[3];
        let cdr_hard_projection_roundoff_estimate =
            norm * hv.projection_roundoff_estimate[i] + bare.projection_roundoff_estimate[3];
        let cdr_hard_numerator_roundoff_sensitivity =
            norm * hv.numerator_roundoff_sensitivity[i] + bare.numerator_roundoff_sensitivity[3];
        Ok(EvanescentHard {
            bare,
            ultraviolet_shift,
            minimal_ir_shift,
            hard_difference,
            lower_hard_residual_over_born,
            hv_hard_epsilon_one,
            cdr_hard_epsilon_one: hv_hard_epsilon_one + hard_difference[3],
            cdr_hard_scalar_abs_error,
            cdr_hard_projection_roundoff_estimate,
            cdr_hard_numerator_roundoff_sensitivity,
        })
    }
}

/// Analytic spin sums of the one-loop ultraviolet and minimal IR operators
/// acting on the evanescent Born and its internal-mass insertion. Powers are
/// ε⁻², ε⁻¹, ε⁰, ε¹; both rows are 2<B|M> with αs/(4π) stripped.
#[derive(Serialize)]
pub struct EvanescentCounterterms {
    pub ultraviolet_shift: [C64; 4],
    pub minimal_ir_shift: [C64; 4],
}

pub fn external_counterterms(
    point: &PhaseSpacePoint,
    mu_squared: f64,
) -> Result<EvanescentCounterterms, String> {
    let norm = 16. * PI * PI;
    let uv = UvCounterterms::new(
        Channel::Gg,
        point.top_mass(),
        mu_squared,
        5,
        TopCoupling::Decoupled,
    )?;
    let ir = PoleOperator::new(point, mu_squared, 5)?;
    let zero = C64::default();
    let mut ultraviolet_shift = [zero; 4];
    let mut minimal_ir_shift = [zero; 4];
    for state in evanescent_spin_states(point)? {
        let tree = [state.amplitudes[0], state.amplitudes[1], zero];
        let dm = [
            state.internal_mass_insertion[0],
            state.internal_mass_insertion[1],
            zero,
        ];
        let born = colour_inner_product(&tree, &GG_COLOUR_GRAM, &tree) * (2. * norm);
        let mass = colour_inner_product(&tree, &GG_COLOUR_GRAM, &dm) * (2. * norm);
        let poles = ir.gg(state.amplitudes);
        for (k, &weight) in state.weights.iter().enumerate() {
            for i in 0..3 - k {
                ultraviolet_shift[i + 1 + k] +=
                    (born * uv.born[i] + mass * uv.mass_insertion[i]) * weight;
            }
            minimal_ir_shift[1 + k] += poles.double_interference * (norm * weight);
            minimal_ir_shift[2 + k] += poles.single_interference * (norm * weight);
        }
    }
    Ok(EvanescentCounterterms {
        ultraviolet_shift,
        minimal_ir_shift,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::amplitude::visit_evanescent_external;

    #[test]
    fn unequal_axis_single_born_pole_enters_the_inclusive_hard_at_positive_order() {
        let p = crate::calculator::published_anchor().unwrap();
        for mu2 in [p.top_mass().powi(2), 2.75 * p.top_mass().powi(2)] {
            // Γ₀ in the s-channel colour basis is independent of the
            // all-outgoing colour-dipole operator used by external_counterterms.
            let soft = super::super::SoftMatrix::new(&p, mu2).unwrap();
            let mut integer_single = [C64::default(); 2];
            visit_evanescent_external(&p, |state, _, _, _, unequal| {
                let tree = [state.amplitudes[0], state.amplitudes[1], C64::default()];
                let single = super::super::dot(&tree, &soft.gamma0(tree)) * 0.5;
                for (slot, n) in integer_single.iter_mut().zip([1, 2]) {
                    let multiplicity = if unequal { n * (n - 1) } else { n };
                    *slot += single * f64::from(multiplicity);
                }
            })
            .unwrap();
            // The second finite difference yields 2b for f(n)=a n + b n²;
            // n=−2ε gives 4b at ε². No ε-weight arrays enter this reference.
            let expected = (integer_single[1] - integer_single[0] * 2.) * 2.;
            let actual = external_counterterms(&p, mu2).unwrap().minimal_ir_shift[3];
            let err = actual - expected;
            let scale = actual.re.hypot(actual.im);
            assert!(
                scale > 1e-10 && err.re.hypot(err.im) < 2e-13 * scale,
                "mu²={mu2} complex Γ₀ projection {expected:?} dipoles {actual:?}"
            );
        }
    }
}
