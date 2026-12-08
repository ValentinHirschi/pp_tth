//! RustFlow auxiliary-mass boundaries and physical differential-equation transport.
//! All invariants are in units of the fixed top mass squared. The loop measure
//! is d^(4−2ε)l/(iπ^(2−ε)). For denominator powers summing to N, restore
//! dimensions by multiplying by (mt²)^(2−ε−N). Couplings, μ^(2ε) and
//! the MS-bar normalization belong to the amplitude projection.

mod boundary;
mod kernel_cache;
mod physical_route;
mod rebind;
pub use physical_route::{CausalDomain, CertifiedCausalRoute};
mod closed_top;
pub use closed_top::{
    ClosedTopFlow, ClosedTopMaster, ClosedTopMasters, ClosedTopPoint, ClosedTopTransport,
};
mod triangle;
pub use triangle::{GluonTriangle, TrianglePoint};
#[cfg(test)]
mod tests;

use std::collections::BTreeMap;
use std::path::Path;
use std::time::{Duration, Instant};

use serde::Deserialize;
use symbolica::domains::float::{Complex, RoundingDirection};
use symbolica::prelude::*;
use symbolica_amflow::algebraic::{
    AlgebraicKernel, AlgebraicKinematicSystem, KernelDiagnostics, KernelRequest, KernelSolution,
    PreparedAlgebraicConnection,
};
use symbolica_amflow::transport_cache::RootGerm;
use symbolica_amflow::{
    ComplexFloat, Error, FlowOptions, Integral, IntegralFamily, KinematicPoint, LaurentExpansion,
    Precision, Prescription, Propagator, RecursionMode, Result, RunContext, RustRedBackend,
    solve_integrals,
};

const FIRST: i32 = -2;
const LAST: i32 = 2;

pub(crate) type Coordinates = BTreeMap<Symbol, Atom>;

#[derive(Deserialize)]
struct ReconstructedMap {
    schema: String,
    variables: Vec<String>,
    coefficients: Vec<Weight>,
}
#[derive(Deserialize)]
struct Weight {
    label: String,
    numerator: Vec<Monomial>,
    denominator: Vec<Monomial>,
}
#[derive(Deserialize)]
struct Monomial {
    powers: Vec<u32>,
    coefficient: String,
}

fn polynomial(terms: &[Monomial], variables: &[&Atom]) -> Result<Atom> {
    let mut sum = Atom::new();
    for term in terms {
        if term.powers.len() != variables.len() {
            return Err(Error::InvalidInput(
                "dimension mismatch in reconstructed coefficient".into(),
            ));
        }
        let coefficient = term
            .coefficient
            .parse::<rug::Rational>()
            .map(Rational::from)
            .map_err(|e| Error::InvalidInput(format!("invalid reconstructed rational: {e}")))?;
        let mut value = Atom::num(coefficient);
        for (symbol, &power) in variables.iter().zip(&term.powers) {
            if power != 0 {
                value *= symbol.pow(i64::from(power));
            }
        }
        sum += value;
    }
    Ok(sum)
}

impl ReconstructedMap {
    fn parse(json: &str, variables: &[&str]) -> Result<Self> {
        let map: Self = serde_json::from_str(json)
            .map_err(|e| Error::InvalidInput(format!("bad modular coefficient map: {e}")))?;
        if map.schema != "pp-tth-rational-map-v1" || map.variables != variables {
            return Err(Error::InvalidInput(
                "incompatible reconstructed coefficient variables".into(),
            ));
        }
        Ok(map)
    }

    fn bind(&self, label: &str, variables: &[&Atom]) -> Result<Atom> {
        let weight = self
            .coefficients
            .iter()
            .find(|weight| weight.label == label)
            .ok_or_else(|| {
                Error::IncompleteReduction(format!("coefficient map is missing {label}"))
            })?;
        let denominator = polynomial(&weight.denominator, variables)?;
        if denominator == Atom::new() {
            return Err(Error::InvalidInput(format!(
                "zero denominator in reconstructed {label}"
            )));
        }
        Ok(polynomial(&weight.numerator, variables)? / denominator)
    }
}

/// Read a weight from the modular reconstruction and bind its variables to
/// arbitrary exact expressions. Call once when preparing a projection or DE.
pub fn bubble_coefficient(label: &str, d: &Atom, s: &Atom) -> Result<Atom> {
    reconstructed_coefficient(
        include_str!("../data/reductions/bubble-reconstruction.json"),
        label,
        d,
        s,
    )
}

/// Bind a two-variable rational weight from a reconstruction supplied as JSON.
pub fn reconstructed_coefficient(json: &str, label: &str, d: &Atom, s: &Atom) -> Result<Atom> {
    ReconstructedMap::parse(json, &["d", "s"])?.bind(label, &[d, s])
}

/// Expand a dimension-only coefficient from a modular reconstruction at
/// D=4−2ε. This exact truncated polynomial operation needs no Atom context.
pub(crate) fn reconstructed_dimension_taylor(json: &str, label: &str) -> Result<[f64; 5]> {
    use rug::Rational as Q;
    let map = ReconstructedMap::parse(json, &["d", "s"])?;
    let weight = map.coefficients.iter().find(|w| w.label == label)
        .ok_or_else(|| Error::IncompleteReduction(format!("coefficient map is missing {label}")))?;
    let expand = |terms: &[Monomial]| -> Result<[Q; 5]> {
        let mut sum: [Q; 5] = std::array::from_fn(|_| Q::new());
        for term in terms {
            let [d, 0] = term.powers.as_slice() else {
                return Err(Error::InvalidInput(format!("invariant remains in {label}")));
            };
            let mut power: [Q; 5] = std::array::from_fn(|_| Q::new());
            power[0] = term.coefficient.parse().map_err(|e| Error::InvalidInput(format!("invalid reconstructed rational: {e}")))?;
            for _ in 0..*d {
                for n in (1..5).rev() {
                    power[n] = power[n].clone()*4 - power[n-1].clone()*2;
                }
                power[0] *= 4;
            }
            for (s,v) in sum.iter_mut().zip(power) { *s += v; }
        }
        Ok(sum)
    };
    let mut result = expand(&weight.numerator)?;
    let denominator = expand(&weight.denominator)?;
    if denominator[0] == 0 { return Err(Error::InvalidInput(format!("singular dimensional coefficient {label}"))); }
    for n in 0..5 {
        for j in 1..=n {
            let lower = &denominator[j]*&result[n-j];
            let lower = Q::from(lower);
            result[n] -= lower;
        }
        result[n] /= &denominator[0];
    }
    Ok(result.map(|q| q.to_f64()))
}

/// A real segment or two segments with an exact upper-half-plane midpoint.
/// Each family admits these routes in its stated physical sheet and chart.
#[derive(Clone, Debug)]
pub enum TransportRoute {
    Real,
    UpperHalfPlane { height: Rational },
}

/// Route for the physical s-channel bubble.
pub type BubbleRoute = TransportRoute;

/// Offline diagnostics for the source and for the physical DE preparation.
#[derive(Clone, Debug)]
pub struct Preparation {
    pub amf: Duration,
    pub physical_connection: Duration,
    /// A valid portable exact preparation was read and used by the numerical kernel.
    pub kernel_cache_hit: bool,
    pub kernel_cache_key: Option<String>,
    pub source_verified_digits: u32,
    pub source_bits: u32,
    /// Largest accepted fit/validation counts and refinement depth among the supplied AMF masters.
    pub fit_samples: usize,
    pub validation_samples: usize,
    pub refinements: usize,
}

/// A physical master vector at the requested endpoint, indexed by Laurent power and master.
/// For an exact source lookup the uncertainties and values are those supplied at the boundary.
#[derive(Clone, Debug)]
pub struct MasterSolution {
    pub coefficients: Vec<Vec<ComplexFloat>>,
    pub errors: Vec<Vec<Float>>,
    pub transport_errors: Vec<Vec<Float>>,
    pub germ: Option<RootGerm>,
    pub verified_digits: u32,
    pub working_bits: u32,
    pub diagnostics: KernelDiagnostics,
}

impl From<KernelSolution> for MasterSolution {
    fn from(solution: KernelSolution) -> Self {
        Self {
            coefficients: solution.coefficients,
            errors: solution.errors,
            transport_errors: solution.transport_errors,
            germ: solution.germ,
            verified_digits: solution.verified_digits,
            working_bits: solution.working_bits,
            diagnostics: solution.diagnostics,
        }
    }
}

/// An ordered set of masters, solved together at one point. Each coefficient
/// row is a Laurent power; its columns have exactly the supplied target order.
pub(crate) struct SharedMasters {
    window: (i32, i32),
    kernel: AlgebraicKernel,
    prepared: PreparedAlgebraicConnection,
    source: Coordinates,
    values: Vec<Vec<ComplexFloat>>,
    errors: Vec<Vec<Float>>,
    prep: Preparation,
}

impl SharedMasters {
    fn prepare(
        family: &IntegralFamily,
        targets: &[Integral],
        source: Coordinates,
        system: AlgebraicKinematicSystem,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<Self> {
        Self::prepare_with_cache(family, targets, source, system, options, context, None)
    }

    fn prepare_with_cache(
        family: &IntegralFamily,
        targets: &[Integral],
        source: Coordinates,
        system: AlgebraicKinematicSystem,
        options: &FlowOptions,
        context: &RunContext,
        cache: Option<(&Path, &str)>,
    ) -> Result<Self> {
        if options.recursion != RecursionMode::Amf
            || options.prescription != Prescription::PlusI0
            || options.dimension != 4
        {
            return Err(Error::InvalidInput(
                "ttH requires AMF, D=4−2 epsilon and the Feynman +i0 sheet".into(),
            ));
        }
        let point = KinematicPoint(
            source
                .iter()
                .map(|(k, v)| (Atom::var(*k), v.clone()))
                .collect(),
        );
        let start = Instant::now();
        let solutions = solve_integrals(
            family,
            targets,
            &point,
            LAST,
            options,
            &RustRedBackend::default(),
            context,
        )?;
        if cache.is_some() {
            return Self::from_boundary_window_cached(
                source,
                &system,
                &solutions,
                start.elapsed(),
                options,
                context,
                FIRST,
                LAST,
                cache,
            );
        }
        Self::from_boundary(
            source,
            &system,
            &solutions,
            start.elapsed(),
            options,
            context,
        )
    }

    /// Compile one rational physical connection from one or more AMF family
    /// solves. The caller supplies each expansion in the global matrix order.
    pub(crate) fn from_boundary(
        source: Coordinates,
        system: &AlgebraicKinematicSystem,
        solutions: &[LaurentExpansion],
        amf: Duration,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<Self> {
        Self::from_boundary_window(
            source, system, solutions, amf, options, context, FIRST, LAST,
        )
    }

    /// Transport an arbitrary contiguous Laurent window, for an epsilon-sheared
    /// but regular rational connection. Each supplied master must carry its own
    /// uncertainties and values for the complete window, including padded zeros.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn from_boundary_window(
        source: Coordinates,
        system: &AlgebraicKinematicSystem,
        solutions: &[LaurentExpansion],
        amf: Duration,
        options: &FlowOptions,
        context: &RunContext,
        first: i32,
        last: i32,
    ) -> Result<Self> {
        Self::from_boundary_window_cached(
            source, system, solutions, amf, options, context, first, last, None,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn from_boundary_window_cached(
        source: Coordinates,
        system: &AlgebraicKinematicSystem,
        solutions: &[LaurentExpansion],
        amf: Duration,
        options: &FlowOptions,
        context: &RunContext,
        first: i32,
        last: i32,
        cache: Option<(&Path, &str)>,
    ) -> Result<Self> {
        options.validate()?;
        context.cancellation.check()?;
        if last < first {
            return Err(Error::InvalidInput("empty Laurent window".into()));
        }
        let orders = usize::try_from(i64::from(last) - i64::from(first) + 1)
            .map_err(|_| Error::Limit("Laurent window is too large".into()))?;
        if solutions.is_empty()
            || system
                .derivatives
                .values()
                .any(|m| m.len() != solutions.len())
        {
            return Err(Error::IncompleteReduction(
                "AMF basis and physical connection dimensions disagree".into(),
            ));
        }
        if !system.roots.is_empty() {
            return Err(Error::Unsupported(
                "the scalar master bank requires a rational connection".into(),
            ));
        }
        let rows = rebind::BoundaryRows::new(solutions, first, last)?;
        let start = Instant::now();
        let stored = kernel_cache::prepare(system, first, last, cache, || {
            system.prepare_connection(orders - 1, options.workers, context)
        })?;
        let kernel = AlgebraicKernel::from_prepared(&stored.connection);
        let physical_connection = start.elapsed();
        let prep = rows.preparation(amf, physical_connection, stored.hit, stored.key);
        let values = rows.values;
        let errors = rows.errors;
        Ok(Self {
            window: (first, last),
            kernel,
            prepared: stored.connection,
            source,
            values,
            errors,
            prep,
        })
    }

    pub(crate) fn preparation(&self) -> &Preparation {
        &self.prep
    }

    pub(crate) fn evaluate(
        &self,
        end: &Coordinates,
        waypoints: &[Coordinates],
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<MasterSolution> {
        self.evaluate_with_error_budget(end, waypoints, options, context, false)
    }

    pub(crate) fn evaluate_with_error_budget(
        &self,
        end: &Coordinates,
        waypoints: &[Coordinates],
        options: &FlowOptions,
        context: &RunContext,
        complete_measured_errors: bool,
    ) -> Result<MasterSolution> {
        if options.prescription != Prescription::PlusI0 || options.dimension != 4 {
            return Err(Error::InvalidInput(
                "physical transport requires D=4−2 epsilon and Feynman +i0".into(),
            ));
        }
        if end == &self.source && waypoints.iter().all(|point| point == end) {
            options.validate()?;
            context.cancellation.check()?;
            return self.at_source(options.digits);
        }
        let mut request = KernelRequest::new(
            &self.source,
            end,
            None,
            &self.values,
            &self.errors,
            self.prep.source_verified_digits,
        );
        request.errors_are_complete = complete_measured_errors;
        self.kernel
            .transport_path(&request, waypoints, options, context)
            .map(MasterSolution::from)
    }

    fn at_source(&self, requested_digits: u32) -> Result<MasterSolution> {
        let precision = Precision {
            bits: self.prep.source_bits,
        };
        let unit = precision.real(1);
        let zero = precision.real(0);
        let mut relative_error = zero.clone();
        for (value, error) in self
            .values
            .iter()
            .flatten()
            .zip(self.errors.iter().flatten())
        {
            if !precision.finite(value) || !error.is_finite() || error < &zero {
                return Err(Error::Accuracy(
                    "invalid scalar boundary value or uncertainty".into(),
                ));
            }
            let norm = precision.norm(value);
            let weight = if norm > unit { &norm } else { &unit };
            let ratio = error.div_round(weight, precision.bits, RoundingDirection::Up);
            if ratio > relative_error {
                relative_error = ratio;
            }
        }
        // floor(bits * log10(2)), with a conservative integer approximation.
        let precision_digits = (u64::from(precision.bits) * 30_102 / 100_000) as u32;
        let mut digits = self.prep.source_verified_digits.min(precision_digits);
        if relative_error > precision.tolerance(digits) {
            let mut upper = digits;
            digits = 0;
            while upper - digits > 1 {
                let middle = digits + (upper - digits) / 2;
                if relative_error <= precision.tolerance(middle) {
                    digits = middle;
                } else {
                    upper = middle;
                }
            }
        }
        if digits < requested_digits {
            return Err(Error::Accuracy(format!(
                "scalar boundary supports {digits} digits, {requested_digits} requested"
            )));
        }
        let mut diagnostics = KernelDiagnostics::default();
        diagnostics.working_bits = precision.bits;
        diagnostics.amplification = 1.;
        diagnostics.inherited_error = relative_error.to_f64();
        Ok(MasterSolution {
            coefficients: self.values.clone(),
            errors: self.errors.clone(),
            transport_errors: self
                .errors
                .iter()
                .map(|row| vec![zero.clone(); row.len()])
                .collect(),
            germ: None,
            verified_digits: digits,
            working_bits: precision.bits,
            diagnostics,
        })
    }
}

/// The physical `q qbar` light-quark vacuum-polarization scalar master.
/// The momentum traversing the two massless propagators obeys p²=x=ŝ/m_t².
pub struct MasslessBubble {
    s: Symbol,
    anchor_x: Rational,
    masters: SharedMasters,
}

fn bubble_system() -> Result<(Symbol, IntegralFamily, AlgebraicKinematicSystem)> {
    let s = symbol!("pp_tth::bubble_s");
    let epsilon = symbol!("pp_tth::bubble_eps");
    let x = Atom::var(s);
    let gram = vec![vec![x.clone()]];
    let family = IntegralFamily {
        name: "ttH_s_channel_massless_bubble".into(),
        loops: vec!["l".into()],
        external: vec!["p".into()],
        propagators: vec![
            Propagator::quadratic(&[1], &[0], Atom::new(), &gram)?,
            Propagator::quadratic(&[1], &[1], Atom::new(), &gram)?,
        ],
        external_gram: gram,
        physical_propagators: 2,
        epsilon,
        dimension: 4,
    };
    let d = Atom::num(4) - Atom::var(epsilon) * 2;
    let coefficient = bubble_coefficient("dB_ds", &d, &x)?;
    let system = AlgebraicKinematicSystem {
        epsilon,
        derivatives: BTreeMap::from([(s, vec![vec![coefficient]])]),
        roots: vec![],
    };
    Ok((s, family, system))
}

impl MasslessBubble {
    pub fn prepare(
        anchor_x: Rational,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<Self> {
        if anchor_x <= Rational::from(0) {
            return Err(Error::InvalidInput(
                "the timelike bubble anchor requires x>0".into(),
            ));
        }
        let (s, family, system) = bubble_system()?;
        let source = BTreeMap::from([(s, Atom::num(anchor_x.clone()))]);
        let masters = SharedMasters::prepare(
            &family,
            &[Integral(vec![1, 1])],
            source,
            system,
            options,
            context,
        )?;
        Ok(Self {
            s,
            anchor_x,
            masters,
        })
    }

    pub fn preparation(&self) -> &Preparation {
        self.masters.preparation()
    }

    pub fn evaluate(
        &self,
        target_x: &Rational,
        route: &BubbleRoute,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<BubbleValues> {
        let start = Instant::now();
        if target_x <= &Rational::from(0) {
            return Err(Error::InvalidInput(
                "the timelike bubble destination requires x>0".into(),
            ));
        }
        let end = BTreeMap::from([(self.s, Atom::num(target_x.clone()))]);
        let waypoints = match route {
            BubbleRoute::Real => vec![],
            BubbleRoute::UpperHalfPlane { height } => {
                if height <= &Rational::from(0) {
                    return Err(Error::InvalidInput(
                        "complex detour height must be positive".into(),
                    ));
                }
                let midpoint = (&self.anchor_x + target_x) / Rational::from(2);
                vec![BTreeMap::from([(
                    self.s,
                    Atom::num(Complex::new(midpoint, height.clone())),
                )])]
            }
        };
        let path_setup = start.elapsed();
        let start = Instant::now();
        let solution = self.masters.evaluate(&end, &waypoints, options, context)?;
        Ok(BubbleValues {
            x: target_x.clone(),
            solution,
            path_setup,
            integration: start.elapsed(),
        })
    }
}

/// Numerical Laurent coefficients including the uncertainties of the AMF source.
pub struct BubbleValues {
    pub x: Rational,
    pub solution: MasterSolution,
    pub path_setup: Duration,
    pub integration: Duration,
}

impl BubbleValues {
    pub fn coefficient(&self, power: i32) -> Option<&ComplexFloat> {
        let i = power.checked_sub(FIRST)?;
        self.solution
            .coefficients
            .get(usize::try_from(i).ok()?)?
            .first()
    }
    pub fn error(&self, power: i32) -> Option<&Float> {
        let i = power.checked_sub(FIRST)?;
        self.solution.errors.get(usize::try_from(i).ok()?)?.first()
    }
}
