//! Sum the complete labelled native one-loop diagrams against a shared scalar bank.

use crate::amplitude::{
    C64, GG_COLOUR_GRAM, GgBorn, QQBAR_COLOUR_GRAM, QqBorn, colour_inner_product,
};
use crate::contraction::{DiagramProjector, MasterProjection, RawAmplitude};
use crate::families::{
    Channel, Inventory, ScalarSector, generate_diagrams, route_diagram, tt_h_model,
};
use crate::kinematics::PhaseSpacePoint;
use crate::master_bank::{BankPoint, PreparedBank, SectorCatalog};
use crate::renormalization::{TopCoupling, VirtualProjection as Subtracted, VirtualProjector};
use serde::Serialize;
use std::{array, f64::consts::PI, time::Instant};
use symbolica_amflow::algebraic::KernelSolution;
use symbolica_amflow::{FlowOptions, RunContext};

const FIRST: i32 = -2;
const ZERO: C64 = C64::new(0., 0.);
const N_LIGHT: u32 = 5;

/// The native SM process contains each of the five massless quark flavours explicitly.
pub struct VirtualProcess {
    channel: Channel,
    diagrams: Vec<(String, DiagramProjector)>,
    pub catalog: SectorCatalog,
}

pub struct VirtualProjection<'a> {
    channel: Channel,
    point: &'a PhaseSpacePoint,
    weights: MasterProjection<'a>,
    last: i32,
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
    /// Absolute propagated scalar error bound on 2 <Born|loop> per epsilon power.
    pub master_abs_error: Vec<f64>,
    /// Estimate from binary64 master accumulation; excludes numerator fitting errors.
    pub projection_roundoff_estimate: Vec<f64>,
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
    /// Estimate from binary64 master accumulation; excludes numerator fitting errors.
    pub projection_roundoff_estimate: Vec<f64>,
    pub diagnostics: VirtualDiagnostics,
}

#[derive(Serialize)]
pub struct VirtualDiagnostics {
    pub graphs: usize,
    pub scalar_targets: usize,
    pub masters: usize,
    pub first_weight_power: i32,
    /// Maximum raw amplitude below the physical ε⁻² leading power, after the common loop factor.
    pub largest_spurious_pole: f64,
    pub highest_master_power_needed: i32,
    pub numerator_holdout_max_scaled_error: f64,
    pub numerator_seconds: f64,
    pub reduction_seconds: f64,
    pub master_transport_seconds: f64,
    pub projection_seconds: f64,
    pub master_verified_digits: u32,
    pub charts: usize,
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
        let diagrams = diagrams
            .iter()
            .map(|g| {
                let program = DiagramProjector::new(g, channel)
                    .map_err(|e| format!("{} preparation: {e}", g.name()))?;
                Ok::<_, String>((g.name().to_string(), program))
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self {
            channel,
            diagrams,
            catalog,
        })
    }

    /// Compute the numerator weights once for all helicities at this point.
    /// The common reduction accounts for surface terms and extra-dimensional moments.
    pub fn project_at<'a>(
        &'a self,
        point: &'a PhaseSpacePoint,
        last: i32,
    ) -> Result<VirtualProjection<'a>, String> {
        if !(FIRST..=2).contains(&last) {
            return Err("supported output orders are ε⁻² through ε²".into());
        }
        let mut weights = MasterProjection::new(&self.catalog, point, last - FIRST)?;
        let mut numerator_seconds = 0.;
        let mut reduction_seconds = 0.;
        for (name, program) in &self.diagrams {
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
            last,
            numerator_seconds,
            reduction_seconds,
        })
    }
}

impl VirtualProjection<'_> {
    pub fn master_order(&self) -> &[ScalarSector] {
        &self.weights.masters
    }
    pub fn highest_master_power_needed(&self) -> i32 {
        self.last - self.weights.first_weight_power().unwrap_or(0).min(0)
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
        result.diagnostics.master_transport_seconds = seconds;
        Ok(result)
    }

    /// Assemble an ordered scalar solution at this point, e.g. after a prescribed complex route.
    pub fn assemble(
        &self,
        ordered: &[ScalarSector],
        masters: &KernelSolution,
        mu_squared: f64,
    ) -> Result<FullVirtual, String> {
        if !mu_squared.is_finite() || mu_squared <= 0. {
            return Err("μ² must be finite and positive".into());
        }
        let t = Instant::now();
        let first_weight = self.weights.first_weight_power().unwrap_or(0);
        let raw = self.weights.project(
            ordered,
            masters,
            FIRST,
            FIRST + first_weight.min(0),
            self.last,
        )?;
        // HEPKit's native trees are −i times the helicity trees in both channels.
        // The conversion of the real-axis loop measure contributes +i/(16 π²).
        // The numerator was evaluated with all external momenta and mt in units of mt.
        let mt = self.point.top_mass();
        let prefactor = -1. / (16. * PI * PI * mt);
        let log_scale = 0.577_215_664_901_532_9 + mu_squared.ln() - 2. * mt.ln();
        let mut scale = vec![prefactor];
        for n in 1..raw.coefficients.len() {
            scale.push(scale[n - 1] * log_scale / n as f64);
        }
        let projector =
            VirtualProjector::new(self.point, mu_squared, N_LIGHT, TopCoupling::Decoupled)?;
        let colour_basis;
        let rows = match self.channel {
            Channel::Qqbar => {
                colour_basis = vec!["octet", "singlet"];
                QqBorn::from_point(self.point)?
                    .helicities
                    .into_iter()
                    .enumerate()
                    .map(|(i, h)| {
                        finalize_row(
                            i,
                            h.helicities,
                            [h.amplitude, ZERO],
                            &QQBAR_COLOUR_GRAM,
                            &raw,
                            &scale,
                            self.last,
                            |bare| projector.qqbar(&h, bare),
                        )
                    })
                    .collect::<Vec<_>>()
            }
            Channel::Gg => {
                colour_basis = vec!["TaTb", "TbTa", "delta_ab"];
                GgBorn::from_point(self.point)?
                    .helicities
                    .into_iter()
                    .enumerate()
                    .map(|(i, h)| {
                        finalize_row(
                            i,
                            h.helicities,
                            [h.amplitudes[0], h.amplitudes[1], ZERO],
                            &GG_COLOUR_GRAM,
                            &raw,
                            &scale,
                            self.last,
                            |bare| projector.gg(&h, bare),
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
        let mut errors = vec![0.; n];
        let mut born = 0.;
        for row in &rows {
            born += row.born;
            for j in 0..n {
                bare[j] += row.bare_interference[j];
                ren[j] += row.renormalized_interference[j];
                errors[j] += row.master_abs_error[j];
                hard[j] += row.hard_interference[j];
                roundoff[j] += row.projection_roundoff_estimate[j];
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
            master_abs_error: errors,
            diagnostics: VirtualDiagnostics {
                graphs: self.weights.graphs,
                scalar_targets: self.weights.unique_target_count(),
                masters: ordered.len(),
                first_weight_power: first_weight,
                largest_spurious_pole: raw
                    .coefficients
                    .iter()
                    .take((FIRST - raw.first) as usize)
                    .flatten()
                    .flatten()
                    .map(|z| prefactor.abs() * z.re.hypot(z.im))
                    .fold(0., f64::max),
                highest_master_power_needed: self.highest_master_power_needed(),
                numerator_holdout_max_scaled_error: self.weights.largest_numerator_check,
                numerator_seconds: self.numerator_seconds,
                reduction_seconds: self.reduction_seconds,
                master_transport_seconds: 0.,
                projection_seconds: t.elapsed().as_secs_f64(),
                master_verified_digits: masters.verified_digits,
                charts: masters.diagnostics.steps,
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
    scale: &[f64],
    last: i32,
    project: impl FnOnce(&[[C64; N]; 5]) -> Subtracted<N>,
) -> VirtualHelicity {
    let born_metric: [f64; N] = array::from_fn(|j| {
        let z = (0..N).fold(ZERO, |v, i| v + born[i] * gram[i][j]);
        z.re.hypot(z.im)
    });
    let n = (last - FIRST + 1) as usize;
    let mut bare = [[ZERO; N]; 5];
    let mut master_abs_error = vec![0.; n];
    let mut roundoff = vec![0.; n];
    for power in FIRST..=last {
        let out = (power - FIRST) as usize;
        let j = (power - raw.first) as usize;
        for (k, &s) in scale.iter().take(j + 1).enumerate() {
            for c in 0..N {
                bare[out][c] += raw.coefficients[j - k][index][c] * s;
                let w = 2.0 * born_metric[c] * s.abs();
                master_abs_error[out] += w * raw.scalar_abs_error[j - k][index][c];
                roundoff[out] += w * raw.projection_roundoff_estimate[j - k][index][c];
            }
        }
    }
    let physical = project(&bare);
    let colours = |a: &[[C64; N]; 5]| a[..n].iter().map(|v| v.to_vec()).collect();
    VirtualHelicity {
        helicities,
        born: colour_inner_product(&born, gram, &born).re,
        bare_amplitudes: colours(&bare),
        renormalized_amplitudes: colours(&physical.renormalized_amplitude),
        hard_amplitudes: colours(&physical.hard_amplitude),
        bare_interference: physical.bare_interference[..n].to_vec(),
        renormalized_interference: physical.renormalized_interference[..n].to_vec(),
        hard_interference: physical.hard_interference[..n].to_vec(),
        master_abs_error,
        projection_roundoff_estimate: roundoff,
    }
}
