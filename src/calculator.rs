//! Reusable one-loop calculators for the full virtual and individual contributions.

mod full;
pub use full::{
    ComplexWaypoint, FULL_VIRTUAL_COUPLING_SCHEME, FULL_VIRTUAL_N_LIGHT, FullVirtualCalculator,
    FullVirtualEvaluation, FullVirtualOptions, FullVirtualPreparation, FullVirtualResult,
    FullVirtualRoute, FullVirtualSource, published_anchor,
};

use std::{path::Path, time::Instant};

use serde::Serialize;
use symbolica::prelude::Rational;
use symbolica_amflow::{FlowOptions, RunContext};

use crate::amplitude::{
    GgBorn, GgLightQuarkLoop, GgLightQuarkProjection, LightQuarkLoop, LightQuarkProjection, QqBorn,
};
use crate::kinematics::{Invariants, PhaseSpacePoint};
use crate::transport::{BubbleRoute, BubbleValues, MasslessBubble, Preparation};

/// Closed massless-quark contributions to q q̄, gg → t t̄ H in the HV scheme.
/// The same dimensionless AMF boundary serves all positive masses and scales.
pub struct LightQuarkCalculator {
    bubble: MasslessBubble,
    projector: LightQuarkProjection,
    gluon_projector: GgLightQuarkProjection,
    transport_options: FlowOptions,
    reused_boundary: bool,
}

#[derive(Serialize)]
pub struct LightQuarkResult<B = QqBorn, L = LightQuarkLoop> {
    pub invariants: Invariants,
    pub born: B,
    pub light_quark_loop: L,
    pub timing: EvaluationTiming,
}

#[derive(Serialize)]
pub struct EvaluationTiming {
    pub born_seconds: f64,
    pub path_setup_seconds: f64,
    pub transport_seconds: f64,
    pub projection_seconds: f64,
    pub charts: usize,
    pub working_bits: u32,
    pub master_verified_digits: u32,
}

impl LightQuarkCalculator {
    /// Solve the causal AMF boundary at ŝ/mt² = 16 and compile its physical DE once.
    pub fn new() -> Result<Self, String> {
        Self::prepare(None)
    }

    /// Open a persistent AMF boundary bank, computing the anchor on the first visit.
    pub fn with_cache(directory: &Path) -> Result<Self, String> {
        Self::prepare(Some(directory))
    }

    fn prepare(directory: Option<&Path>) -> Result<Self, String> {
        let boundary_options = FlowOptions {
            digits: 22,
            workers: 1,
            ..Default::default()
        };
        let transport_options = FlowOptions {
            digits: 16,
            guard_digits: 4,
            series_order: 80,
            workers: 1,
            ..Default::default()
        };
        let projector = LightQuarkProjection::prepare()?;
        let gluon_projector = GgLightQuarkProjection::prepare()?;
        let context = RunContext::default();
        let anchor = Rational::from(16);
        let (bubble, reused_boundary) = match directory {
            Some(path) => MasslessBubble::prepare_cached(anchor, path, &boundary_options, &context),
            None => {
                MasslessBubble::prepare(anchor, &boundary_options, &context).map(|b| (b, false))
            }
        }
        .map_err(|e| e.to_string())?;
        Ok(Self {
            bubble,
            projector,
            gluon_projector,
            transport_options,
            reused_boundary,
        })
    }

    pub fn preparation(&self) -> &Preparation {
        self.bubble.preparation()
    }

    pub fn reused_boundary(&self) -> bool {
        self.reused_boundary
    }

    /// Evaluate every helicity through ε². μ² has the same units as mt².
    pub fn evaluate(
        &self,
        point: &PhaseSpacePoint,
        mu_squared: f64,
        n_light: u32,
    ) -> Result<LightQuarkResult, String> {
        self.evaluate_channel(point, mu_squared, QqBorn::from_point, |born, scalar| {
            self.projector.evaluate(born, scalar, mu_squared, n_light)
        })
    }

    /// Evaluate the gluon-fusion contribution of n_light closed massless flavours.
    pub fn evaluate_gg(
        &self,
        point: &PhaseSpacePoint,
        mu_squared: f64,
        n_light: u32,
    ) -> Result<LightQuarkResult<GgBorn, GgLightQuarkLoop>, String> {
        self.evaluate_channel(point, mu_squared, GgBorn::from_point, |born, scalar| {
            self.gluon_projector
                .evaluate(born, scalar, mu_squared, n_light)
        })
    }

    fn evaluate_channel<B, L>(
        &self,
        point: &PhaseSpacePoint,
        mu_squared: f64,
        born_at: impl FnOnce(&PhaseSpacePoint) -> Result<B, String>,
        project: impl FnOnce(&B, &BubbleValues) -> Result<L, String>,
    ) -> Result<LightQuarkResult<B, L>, String> {
        if !(mu_squared.is_finite() && mu_squared > 0.) {
            return Err("μ² must be finite and positive".into());
        }
        let start = Instant::now();
        let born = born_at(point)?;
        let born_seconds = start.elapsed().as_secs_f64();
        let invariants = point.invariants();
        // Preserve the input's binary64 value exactly when binding the DE.
        let x = rug::Rational::from_f64(invariants.s12).ok_or("ŝ/mt² must be finite")?;
        let scalar = self
            .bubble
            .evaluate(
                &Rational::from(x),
                &BubbleRoute::Real,
                &self.transport_options,
                &RunContext::default(),
            )
            .map_err(|e| e.to_string())?;
        let start = Instant::now();
        let light_quark_loop = project(&born, &scalar)?;
        let timing = EvaluationTiming {
            born_seconds,
            path_setup_seconds: scalar.path_setup.as_secs_f64(),
            transport_seconds: scalar.integration.as_secs_f64(),
            projection_seconds: start.elapsed().as_secs_f64(),
            charts: scalar.solution.diagnostics.steps,
            working_bits: scalar.solution.working_bits,
            master_verified_digits: scalar.solution.verified_digits,
        };
        Ok(LightQuarkResult {
            invariants,
            born,
            light_quark_loop,
            timing,
        })
    }
}
