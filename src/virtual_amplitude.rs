//! Sum the complete labelled native one-loop diagrams against a shared scalar bank.

use crate::amplitude::{
    C64, GG_COLOUR_GRAM, GgBorn, QQBAR_COLOUR_GRAM, QqBorn, colour_inner_product,
};
use crate::contraction::{
    ColourHelicities, DiagramProjector, MasterProjection, MasterValues, MissingTableRows,
    NumeratorAccuracy, PointReductionTable, RawAmplitude,
};
use crate::families::{
    Channel, Inventory, ScalarSector, generate_diagrams, route_diagram, tt_h_model,
};
use crate::kinematics::PhaseSpacePoint;
use crate::master_bank::{BankPoint, PreparedBank, SectorCatalog};
use crate::renormalization::{TopCoupling, VirtualProjection as Subtracted, VirtualProjector};
use serde::Serialize;
use std::{array, f64::consts::PI, time::Instant};
use symbolica_amflow::{FlowOptions, LaurentExpansion, Precision, RunContext};

const FIRST: i32 = -2;
const ZERO: C64 = C64::new(0., 0.);
const N_LIGHT: u32 = 5;

/// The native SM process contains each of the five massless quark flavours explicitly.
pub struct VirtualProcess {
    channel: Channel,
    diagrams: Vec<feynkit_graph::FeynmanDiagram>,
    programs: Vec<DiagramProjector>,
    pub catalog: SectorCatalog,
}

pub struct VirtualProjection<'a> {
    channel: Channel,
    point: &'a PhaseSpacePoint,
    weights: MasterProjection<'a>,
    born: BornAmplitudes,
    last: i32,
    numerator_tolerance: f64,
    pub numerator_seconds: f64,
    pub reduction_seconds: f64,
}

#[derive(Serialize)]
pub struct VirtualHelicity {
    pub helicities: [i8; 4],
    pub born: f64,
    /// Rows are epsilon powers, columns follow FullVirtual::colour_basis.
    pub bare_amplitudes: Vec<Vec<C64>>,
    pub renormalized_amplitudes: Vec<Vec<C64>>,
    pub hard_amplitudes: Vec<Vec<C64>>,
    pub bare_interference: Vec<C64>,
    pub renormalized_interference: Vec<C64>,
    pub hard_interference: Vec<C64>,
    /// Scaled scalar uncertainty of each complex colour amplitude, indexed
    /// [epsilon power][ordered colour]. The same scalar contribution enters
    /// the bare, renormalized and hard amplitudes.
    pub colour_master_abs_error: Vec<Vec<f64>>,
    /// Final scalar-convolution/float-conversion estimate in the same slots.
    pub colour_projection_roundoff_estimate: Vec<Vec<f64>>,
    /// Binary64 numerator-conditioning sensitivity in the same slots.
    pub colour_numerator_roundoff_sensitivity: Vec<Vec<f64>>,
    /// Absolute propagated scalar error bound on 2 <Born|loop> per epsilon power.
    pub master_abs_error: Vec<f64>,
    /// Estimate for the final master convolution and conversion to binary64.
    pub projection_roundoff_estimate: Vec<f64>,
    /// One binary64 epsilon times the sum of absolute graph-target terms
    /// times the available scalar magnitudes, propagated to the interference.
    pub numerator_roundoff_sensitivity: Vec<f64>,
}

#[derive(Serialize)]
pub struct FullVirtual {
    pub channel: Channel,
    pub n_light: u32,
    pub mu_squared: f64,
    pub epsilon_powers: Vec<i32>,
    pub colour_basis: Vec<&'static str>,
    pub helicities: Vec<VirtualHelicity>,
    pub born: f64,
    pub bare_interference: Vec<C64>,
    pub renormalized_interference: Vec<C64>,
    pub hard_interference: Vec<C64>,
    pub master_abs_error: Vec<f64>,
    /// Estimate for the final master convolution and conversion to binary64.
    pub projection_roundoff_estimate: Vec<f64>,
    pub numerator_roundoff_sensitivity: Vec<f64>,
    pub diagnostics: VirtualDiagnostics,
}

#[derive(Serialize)]
pub struct VirtualDiagnostics {
    pub graphs: usize,
    pub scalar_targets: usize,
    pub modular_table_targets: usize,
    pub exact_recurrence_targets: usize,
    pub modular_local_masters: usize,
    pub masters: usize,
    pub first_weight_power: i32,
    /// Maximum raw amplitude below the physical ε⁻² leading power, after the common loop factor.
    pub largest_spurious_pole: f64,
    pub highest_master_power_needed: i32,
    pub numerator_holdout_max_scaled_error: f64,
    pub numerator_accuracy: NumeratorAccuracy,
    pub numerator_seconds: f64,
    pub reduction_seconds: f64,
    pub master_transport_seconds: f64,
    pub projection_seconds: f64,
    /// Scalar source used for this result.
    pub master_source: String,
    pub master_verified_digits: u32,
    pub charts: usize,
}

enum BornAmplitudes {
    Quark(QqBorn),
    Gluon(GgBorn),
}

impl BornAmplitudes {
    /// Coefficient of each ordered loop colour in 2⟨M0|M1⟩.
    fn interference_factors(&self) -> ColourHelicities {
        fn factor<const N: usize>(born: [C64; N], gram: &[[f64; N]; N]) -> [C64; 3] {
            let mut row = [ZERO; 3];
            for (i, amplitude) in born.iter().enumerate() {
                for (v, &g) in row.iter_mut().zip(&gram[i]) {
                    *v += amplitude.conj() * (2.0 * g);
                }
            }
            row
        }
        match self {
            Self::Quark(tree) => {
                array::from_fn(|i| factor([tree.helicities[i].amplitude, ZERO], &QQBAR_COLOUR_GRAM))
            }
            Self::Gluon(tree) => array::from_fn(|i| {
                let [a, b] = tree.helicities[i].amplitudes;
                factor([a, b, ZERO], &GG_COLOUR_GRAM)
            }),
        }
    }
}

impl VirtualProcess {
    pub fn new(channel: Channel) -> Result<Self, String> {
        let diagrams = generate_diagrams(channel, 1, tt_h_model()?)?.diagrams;
        if diagrams.is_empty() {
            return Err("no native one-loop graphs were generated".into());
        }
        let routes = diagrams
            .iter()
            .map(route_diagram)
            .collect::<Result<Vec<_>, _>>()?;
        let catalog = SectorCatalog::new(&Inventory::from_graphs(&routes));
        let programs = diagrams
            .iter()
            .map(|g| {
                DiagramProjector::new(g, channel)
                    .map_err(|e| format!("{} preparation: {e}", g.name()))
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self {
            channel,
            diagrams,
            programs,
            catalog,
        })
    }

    /// Use the same compiled process and ordered sectors for the additional
    /// inclusive gluon external states. A supplied modular table is strict.
    pub fn project_cdr_at<'a>(
        &'a self,
        point: &'a PhaseSpacePoint,
        table: Option<&PointReductionTable>,
    ) -> Result<crate::two_loop_ir::full_gluon::evanescent::EvanescentWeights<'a>, String> {
        if self.channel != Channel::Gg {
            return Err("the joint gluon external-spin density requires channel gg".into());
        }
        crate::two_loop_ir::full_gluon::evanescent::EvanescentProcess::project_catalogue(
            &self.diagrams,
            &self.catalog,
            point,
            None,
            crate::contraction::EvanescentColour::All,
            table,
        )
    }

    /// Compute the numerator weights once for all helicities at this point.
    /// The common reduction accounts for surface terms and extra-dimensional moments.
    pub fn project_at<'a>(
        &'a self,
        point: &'a PhaseSpacePoint,
        last: i32,
    ) -> Result<VirtualProjection<'a>, String> {
        self.project_inner(point, last, None)
    }

    /// Use a point-specialized reconstruction of every signed scalar target.
    /// A missing row or a mismatched point is an error.
    pub fn project_at_with_table<'a>(
        &'a self,
        point: &'a PhaseSpacePoint,
        last: i32,
        table: &PointReductionTable,
    ) -> Result<VirtualProjection<'a>, String> {
        table.check_channel(self.channel)?;
        self.project_inner(point, last, Some(table))
    }

    fn project_inner<'a>(
        &'a self,
        point: &'a PhaseSpacePoint,
        last: i32,
        table: Option<&PointReductionTable>,
    ) -> Result<VirtualProjection<'a>, String> {
        if !(FIRST..=2).contains(&last) {
            return Err("supported output orders are ε⁻² through ε²".into());
        }
        let born = match self.channel {
            Channel::Qqbar => BornAmplitudes::Quark(QqBorn::from_point(point)?),
            Channel::Gg => BornAmplitudes::Gluon(GgBorn::from_point(point)?),
        };
        let weights = MasterProjection::new(&self.catalog, point, last - FIRST)?
            .with_born_interference(&born.interference_factors());
        let mut weights = match table {
            Some(rows) => weights.with_table(rows, MissingTableRows::Error)?,
            None => weights,
        };
        let mut numerator_seconds = 0.;
        let mut reduction_seconds = 0.;
        for (graph, program) in self.diagrams.iter().zip(&self.programs) {
            let name = graph.name();
            let t = Instant::now();
            let targets = program
                .at(point)
                .map_err(|e| format!("{name} numerator: {e}"))?;
            numerator_seconds += t.elapsed().as_secs_f64();
            let t = Instant::now();
            weights
                .add(&targets)
                .map_err(|e| format!("{name} scalar reduction: {e}"))?;
            reduction_seconds += t.elapsed().as_secs_f64();
        }
        Ok(VirtualProjection {
            channel: self.channel,
            point,
            weights,
            born,
            last,
            numerator_tolerance: 1e-8,
            numerator_seconds,
            reduction_seconds,
        })
    }
}

impl VirtualProjection<'_> {
    /// Compare independent numerator holdouts with the specified relative tolerance.
    /// Direct projections report a default target of 1e-8.
    pub fn with_numerator_tolerance(mut self, tolerance: f64) -> Result<Self, String> {
        if !tolerance.is_finite() || tolerance <= 0. {
            return Err("the numerator tolerance must be finite and positive".into());
        }
        self.numerator_tolerance = tolerance;
        Ok(self)
    }

    fn first_output(&self) -> i32 {
        FIRST + self.weights.first_weight_power().unwrap_or(0).min(0)
    }

    /// The HEPKit tree phase is −i relative to the helicity convention, and
    /// the raw loop integral uses d^Dk/(iπ^(D/2)) with momenta in units of mt.
    fn physical_scale(&self, mu_squared: f64) -> Result<Vec<f64>, String> {
        if !mu_squared.is_finite() || mu_squared <= 0. {
            return Err("μ² must be finite and positive".into());
        }
        let mt = self.point.top_mass();
        let log_scale = 0.577_215_664_901_532_9 + mu_squared.ln() - 2. * mt.ln();
        let mut scale = vec![-1. / (16. * PI * PI * mt)];
        for n in 1..=(self.last - self.first_output()) as usize {
            scale.push(scale[n - 1] * log_scale / n as f64);
        }
        Ok(scale)
    }

    pub fn master_order(&self) -> &[ScalarSector] {
        &self.weights.masters
    }
    pub fn highest_master_power_needed(&self) -> i32 {
        self.last - self.weights.first_weight_power().unwrap_or(0).min(0)
    }

    /// Highest scalar order consumed by each ordered column, including negative powers
    /// in the exact dimensional reductions. A column with no weight is unused.
    pub fn required_master_orders(&self) -> Vec<Option<i32>> {
        (0..self.master_order().len())
            .map(|j| {
                self.weights
                    .first_power_for_master(j)
                    .map(|p| self.last - p)
            })
            .collect()
    }

    /// Transport a prepared bank to the same physical event as the numerator weights.
    pub fn evaluate(
        &self,
        bank: &PreparedBank,
        mu_squared: f64,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<FullVirtual, String> {
        let destination = BankPoint::from_point(self.point).map_err(|e| e.to_string())?;
        let start = Instant::now();
        let values = bank
            .evaluate_at(&destination, options, context)
            .map_err(|e| e.to_string())?;
        let seconds = start.elapsed().as_secs_f64();
        let mut result = self.assemble(&bank.connection.masters, &values, mu_squared)?;
        let source = match bank.source_provenance() {
            crate::master_bank::BankSource::NativeAmf { restored: false } => "native RustFlow AMF",
            crate::master_bank::BankSource::NativeAmf { restored: true } => {
                "cached native RustFlow AMF"
            }
            crate::master_bank::BankSource::SuppliedMeasurements => "supplied scalar measurements",
        };
        result.diagnostics.master_source = format!("{source} with RustFlow transport");
        result.diagnostics.master_transport_seconds = seconds;
        Ok(result)
    }

    /// Assemble an ordered scalar solution at this point, e.g. after a prescribed complex route.
    pub fn assemble(
        &self,
        ordered: &[ScalarSector],
        masters: &impl MasterValues,
        mu_squared: f64,
    ) -> Result<FullVirtual, String> {
        let start = Instant::now();
        let raw = self.weights.project_scaled(
            ordered,
            masters,
            FIRST,
            self.first_output(),
            self.last,
            &self.physical_scale(mu_squared)?,
        )?;
        self.finish(
            raw,
            mu_squared,
            "RustFlow transport",
            masters.verified_digits(),
            masters.accepted_charts(),
            start,
        )
    }

    /// Reuse a scalar solution for a channel whose ordered basis is contained
    /// in a larger one. For example, both partonic channels can use one
    /// transport of the gluon-channel master vector.
    pub fn assemble_shared(
        &self,
        at: &BankPoint,
        source_order: &[ScalarSector],
        values: &impl MasterValues,
        source: &str,
        mu_squared: f64,
    ) -> Result<FullVirtual, String> {
        let start = Instant::now();
        self.check_scalar_point(at)?;
        if source.is_empty() {
            return Err("a scalar source description is required".into());
        }
        if source_order == self.master_order() {
            let mut result = self.assemble(source_order, values, mu_squared)?;
            result.diagnostics.master_source = source.to_owned();
            return Ok(result);
        }
        let by_key: std::collections::BTreeMap<_, _> = source_order
            .iter()
            .enumerate()
            .map(|(j, key)| (key, j))
            .collect();
        if source_order.len() != by_key.len() || source_order.len() <= self.master_order().len() {
            return Err(
                "expected an ordered channel basis or a larger basis with distinct keys".into(),
            );
        }
        let columns = self
            .master_order()
            .iter()
            .map(|key| {
                by_key.get(key).copied().ok_or_else(|| {
                    "required scalar master is absent from the shared bank".to_owned()
                })
            })
            .collect::<Result<Vec<_>, _>>()?;
        fn select<T: Clone>(
            rows: &[Vec<T>],
            size: usize,
            columns: &[usize],
        ) -> Result<Vec<Vec<T>>, String> {
            rows.iter()
                .map(|row| {
                    if row.len() != size {
                        return Err("shared scalar row width differs from its key count".into());
                    }
                    Ok(columns.iter().map(|&j| row[j].clone()).collect())
                })
                .collect()
        }
        let coefficients = select(values.coefficients(), source_order.len(), &columns)?;
        let errors = select(values.errors(), source_order.len(), &columns)?;
        let raw = self.weights.project_scaled_values(
            self.master_order(),
            &coefficients,
            &errors,
            FIRST,
            self.first_output(),
            self.last,
            &self.physical_scale(mu_squared)?,
        )?;
        self.finish(
            raw,
            mu_squared,
            source,
            values.verified_digits(),
            values.accepted_charts(),
            start,
        )
    }

    /// Check that source coordinates describe this physical event, to the
    /// precision of the supplied four-momenta and reconstructed invariants.
    pub fn check_scalar_point(&self, at: &BankPoint) -> Result<(), String> {
        check_scalar_point(self.point, at)
    }

    /// Assemble independent scalar measurements in the raw d^Dk/(iπ^(D/2)) measure.
    /// The supplied point and master order must identify the same physical scalar bank.
    /// The tolerance permits a published rational source to be represented by reconstructed
    /// binary64 momenta. Every scalar coefficient used by a helicity must have an uncertainty.
    pub fn assemble_supplied(
        &self,
        at: &BankPoint,
        ordered: &[ScalarSector],
        series: &[LaurentExpansion],
        source: &str,
        mu_squared: f64,
    ) -> Result<FullVirtual, String> {
        let start = Instant::now();
        self.check_scalar_point(at)?;
        let (raw, digits) = project_supplied(
            &self.weights,
            ordered,
            series,
            source,
            self.first_output(),
            self.last,
            &self.physical_scale(mu_squared)?,
        )?;
        self.finish(raw, mu_squared, source, digits, 0, start)
    }

    fn finish(
        &self,
        raw: RawAmplitude,
        mu_squared: f64,
        source: &str,
        verified_digits: u32,
        charts: usize,
        start: Instant,
    ) -> Result<FullVirtual, String> {
        let first_weight = self.weights.first_weight_power().unwrap_or(0);
        let projector =
            VirtualProjector::new(self.point, mu_squared, N_LIGHT, TopCoupling::Decoupled)?;
        let colour_basis;
        let budgets = raw
            .interference_abs_error
            .as_deref()
            .ok_or("missing scalar error projection onto the Born interference")?;
        let rows = match &self.born {
            BornAmplitudes::Quark(tree) => {
                colour_basis = vec!["octet", "singlet"];
                tree.helicities
                    .iter()
                    .enumerate()
                    .map(|(i, h)| {
                        finalize_row(
                            i,
                            h.helicities,
                            [h.amplitude, ZERO],
                            &QQBAR_COLOUR_GRAM,
                            &raw,
                            budgets,
                            self.last,
                            |bare| projector.qqbar(h, bare),
                        )
                    })
                    .collect::<Vec<_>>()
            }
            BornAmplitudes::Gluon(tree) => {
                colour_basis = vec!["TaTb", "TbTa", "delta_ab"];
                tree.helicities
                    .iter()
                    .enumerate()
                    .map(|(i, h)| {
                        finalize_row(
                            i,
                            h.helicities,
                            [h.amplitudes[0], h.amplitudes[1], ZERO],
                            &GG_COLOUR_GRAM,
                            &raw,
                            budgets,
                            self.last,
                            |bare| projector.gg(h, bare),
                        )
                    })
                    .collect::<Vec<_>>()
            }
        };
        let n = (self.last - FIRST + 1) as usize;
        let mut bare = vec![ZERO; n];
        let mut ren = vec![ZERO; n];
        let mut hard = vec![ZERO; n];
        let mut roundoff = vec![0.; n];
        let mut numerator_sensitivity = vec![0.; n];
        let errors = (FIRST..=self.last)
            .map(|power| budgets[(power - raw.first) as usize][16])
            .collect::<Vec<_>>();
        let mut born = 0.;
        for row in &rows {
            born += row.born;
            for j in 0..n {
                bare[j] += row.bare_interference[j];
                ren[j] += row.renormalized_interference[j];
                hard[j] += row.hard_interference[j];
                roundoff[j] += row.projection_roundoff_estimate[j];
                numerator_sensitivity[j] += row.numerator_roundoff_sensitivity[j];
            }
        }
        if !bare
            .iter()
            .chain(&ren)
            .chain(&hard)
            .all(|z| z.re.is_finite() && z.im.is_finite())
            || !errors.iter().all(|e| e.is_finite())
        {
            return Err("non-finite full one-loop interference".into());
        }
        Ok(FullVirtual {
            channel: self.channel,
            n_light: N_LIGHT,
            mu_squared,
            epsilon_powers: (FIRST..=self.last).collect(),
            colour_basis,
            helicities: rows,
            born,
            bare_interference: bare,
            renormalized_interference: ren,
            hard_interference: hard,
            projection_roundoff_estimate: roundoff,
            numerator_roundoff_sensitivity: numerator_sensitivity,
            master_abs_error: errors,
            diagnostics: VirtualDiagnostics {
                graphs: self.weights.graphs,
                scalar_targets: self.weights.unique_target_count(),
                modular_table_targets: self.weights.table_target_count(),
                exact_recurrence_targets: self.weights.exact_target_count(),
                modular_local_masters: self.weights.table_local_master_count(),
                masters: self.master_order().len(),
                first_weight_power: first_weight,
                largest_spurious_pole: raw
                    .coefficients
                    .iter()
                    .take((FIRST - raw.first) as usize)
                    .flatten()
                    .flatten()
                    .map(|z| z.re.hypot(z.im))
                    .fold(0., f64::max),
                highest_master_power_needed: self.highest_master_power_needed(),
                numerator_holdout_max_scaled_error: self.weights.largest_numerator_check,
                numerator_accuracy: self.weights.numerator_accuracy(self.numerator_tolerance)?,
                numerator_seconds: self.numerator_seconds,
                reduction_seconds: self.reduction_seconds,
                master_transport_seconds: 0.,
                projection_seconds: start.elapsed().as_secs_f64(),
                master_source: source.to_owned(),
                master_verified_digits: verified_digits,
                charts,
            },
        })
    }
}

fn finalize_row<const N: usize>(
    index: usize,
    helicities: [i8; 4],
    born: [C64; N],
    gram: &[[f64; N]; N],
    raw: &RawAmplitude,
    interference_errors: &[[f64; 17]],
    last: i32,
    project: impl FnOnce(&[[C64; N]; 5]) -> Subtracted<N>,
) -> VirtualHelicity {
    let born_metric: [f64; N] = array::from_fn(|j| {
        let z = (0..N).fold(ZERO, |v, i| v + born[i] * gram[i][j]);
        z.re.hypot(z.im)
    });
    let n = (last - FIRST + 1) as usize;
    let mut bare = [[ZERO; N]; 5];
    let master_abs_error = (FIRST..=last)
        .map(|power| interference_errors[(power - raw.first) as usize][index])
        .collect::<Vec<_>>();
    let mut roundoff = vec![0.; n];
    let mut numerator_sensitivity = vec![0.; n];
    for power in FIRST..=last {
        let out = (power - FIRST) as usize;
        let j = (power - raw.first) as usize;
        for c in 0..N {
            bare[out][c] = raw.coefficients[j][index][c];
            let w = 2.0 * born_metric[c];
            roundoff[out] += w * raw.projection_roundoff_estimate[j][index][c];
            numerator_sensitivity[out] += w * raw.numerator_roundoff_sensitivity[j][index][c];
        }
    }
    let physical = project(&bare);
    let colours = |a: &[[C64; N]; 5]| a[..n].iter().map(|v| v.to_vec()).collect();
    let colour_errors = |a: &[[[f64; 3]; 16]]| {
        (FIRST..=last)
            .map(|power| a[(power - raw.first) as usize][index][..N].to_vec())
            .collect()
    };
    VirtualHelicity {
        helicities,
        born: colour_inner_product(&born, gram, &born).re,
        bare_amplitudes: colours(&bare),
        renormalized_amplitudes: colours(&physical.renormalized_amplitude),
        hard_amplitudes: colours(&physical.hard_amplitude),
        bare_interference: physical.bare_interference[..n].to_vec(),
        renormalized_interference: physical.renormalized_interference[..n].to_vec(),
        hard_interference: physical.hard_interference[..n].to_vec(),
        colour_master_abs_error: colour_errors(&raw.scalar_abs_error),
        colour_projection_roundoff_estimate: colour_errors(&raw.projection_roundoff_estimate),
        colour_numerator_roundoff_sensitivity: colour_errors(&raw.numerator_roundoff_sensitivity),
        master_abs_error,
        projection_roundoff_estimate: roundoff,
        numerator_roundoff_sensitivity: numerator_sensitivity,
    }
}

/// Compare a measured scalar chart with its physical numerator event.
pub(crate) fn check_scalar_point(point: &PhaseSpacePoint, at: &BankPoint) -> Result<(), String> {
    let inv = point.invariants();
    let coordinates = inv.coordinates();
    for (a, b) in at
        .coordinates
        .iter()
        .zip(coordinates)
        .chain(std::iter::once((
            &at.higgs_mass_squared,
            inv.higgs_mass_squared,
        )))
    {
        let a = a.to_f64();
        if !a.is_finite() || (a - b).abs() > 64.0 * f64::EPSILON * a.abs().max(b.abs()).max(1.) {
            return Err("scalar solution belongs to a different kinematic point".into());
        }
    }
    Ok(())
}

/// Consume each column only through the order required by its actual valuation.
pub(crate) fn project_supplied(
    weights: &MasterProjection<'_>,
    ordered: &[ScalarSector],
    series: &[LaurentExpansion],
    source: &str,
    first_output: i32,
    last: i32,
    scale: &[f64],
) -> Result<(RawAmplitude, u32), String> {
    if ordered != weights.masters.as_slice() || series.len() != ordered.len() || source.is_empty() {
        return Err(
            "supplied measurements require a source and the full ordered scalar basis".into(),
        );
    }
    let required: Vec<_> = (0..ordered.len())
        .map(|j| weights.first_power_for_master(j).map(|p| last - p))
        .collect();
    let highest = required
        .iter()
        .flatten()
        .copied()
        .max()
        .unwrap_or(FIRST)
        .max(FIRST);
    let precision = Precision::decimal(32).map_err(|e| e.to_string())?;
    let mut coefficients = Vec::new();
    let mut errors = Vec::new();
    let mut digits = None;
    for order in FIRST..=highest {
        let mut values = Vec::with_capacity(ordered.len());
        let mut bounds = Vec::with_capacity(ordered.len());
        for (j, (row, needed)) in series.iter().zip(&required).enumerate() {
            if needed.is_some_and(|n| order <= n) {
                let value = row.coefficients.get(&order).ok_or_else(|| {
                    format!("missing scalar from {source}: column {j} requires epsilon^{order}")
                })?;
                let error = row.comparison_errors.get(&order).ok_or_else(|| {
                    format!("missing scalar uncertainty from {source}: column {j}, epsilon^{order}")
                })?;
                values.push(value.clone());
                bounds.push(error.clone());
                let d = row.verified_digits.unwrap_or(0);
                digits = Some(digits.map_or(d, |prior: u32| prior.min(d)));
            } else {
                // This cell cannot enter a requested Laurent coefficient.
                values.push(precision.zero());
                bounds.push(precision.real(0));
            }
        }
        coefficients.push(values);
        errors.push(bounds);
    }
    let raw = weights.project_scaled_values(
        ordered,
        &coefficients,
        &errors,
        FIRST,
        first_output,
        last,
        scale,
    )?;
    Ok((raw, digits.unwrap_or(0)))
}
