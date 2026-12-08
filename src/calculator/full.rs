mod bank;
use crate::contraction::PointReductionTable;
use crate::families::{Channel, ScalarSector};
use crate::kinematics::{Invariants, Orientation, PhaseSpacePoint};
use crate::master_bank::{BankPoint, BankSource, PhysicalConnection, PublishedBoundary};
use crate::transport::CausalDomain;
use crate::virtual_amplitude::{FullVirtual, VirtualProcess, VirtualProjection};
use bank::EventBank;
use serde::{Deserialize, Serialize};
use std::{path::Path, sync::OnceLock, time::Instant};
use symbolica::prelude::{Complex, Matrix, Q, Rational};
use symbolica_amflow::{FlowOptions, Precision, RunContext};

/// The generated process sums the five massless quark flavours explicitly.
pub const FULL_VIRTUAL_N_LIGHT: u32 = 5;
pub const FULL_VIRTUAL_COUPLING_SCHEME: &str =
    "MS-bar alpha_s with five active massless quark flavours and a decoupled top";

/// Select the scalar source explicitly. The ancillary reader accepts the
/// measured physical point of Buccioni et al. (arXiv:2312.10015).
#[derive(Clone, Copy)]
pub enum FullVirtualSource<'a> {
    NativeAmf {
        boundary_cache: Option<&'a Path>,
    },
    Buccioni {
        directory: &'a Path,
        connection_cache: Option<&'a Path>,
    },
}

impl<'a> FullVirtualSource<'a> {
    pub fn from_paths(
        boundary_cache: Option<&'a Path>,
        published_boundary: Option<&'a Path>,
    ) -> Self {
        match published_boundary {
            Some(directory) => Self::Buccioni {
                directory,
                connection_cache: boundary_cache,
            },
            None => Self::NativeAmf { boundary_cache },
        }
    }
}

/// Physical four-momenta representing the authors' exact rational ancillary
/// anchor. The scalar geometry retains their unrounded rational coordinates.
pub fn published_anchor() -> Result<PhaseSpacePoint, String> {
    let source = PublishedBoundary::point();
    let mt = PublishedBoundary::top_mass_squared().to_f64().sqrt();
    let mh = mt * source.higgs_mass_squared.to_f64().sqrt();
    PhaseSpacePoint::from_invariants(
        source.coordinates.each_ref().map(|v| v.to_f64()),
        mt,
        mh,
        Orientation::Negative,
    )
    .map_err(|e| e.to_string())
}

/// Absolute (s12,t13,t14,t23,t24)/mt², each component [real, imaginary].
/// Consecutive points define straight complex segments in this order.
pub type ComplexWaypoint = [[f64; 2]; 5];

#[derive(Clone, Copy, Default)]
pub struct FullVirtualEvaluation<'a> {
    pub waypoints: &'a [ComplexWaypoint],
    /// Ask the physical-domain checker to construct a certified causal contour.
    pub causal_height: Option<f64>,
    pub reduction_table: Option<&'a PointReductionTable>,
    /// Optional event-specific decimal precision, up to the configured source precision.
    pub warm_digits: Option<u32>,
}

impl FullVirtualEvaluation<'_> {
    pub fn validate_route(&self) -> Result<(), String> {
        if let Some(h) = self.causal_height {
            if !self.waypoints.is_empty() {
                return Err(
                    "choose either explicit waypoints or causal_height for an event".into(),
                );
            }
            if !h.is_finite() || h <= 0.0 || !(3.0 * h).is_finite() {
                return Err("causal_height must be finite and positive".into());
            }
        }
        Ok(())
    }
}

#[derive(Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum FullVirtualRoute {
    ExactAnchor,
    CertifiedReal {
        checked_surfaces: usize,
        subdivisions: usize,
    },
    ExplicitWaypoints {
        prescribed_waypoints: usize,
    },
    CertifiedCausal {
        height: f64,
        checked_surfaces: usize,
        subdivisions: usize,
    },
}

#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(default)]
pub struct FullVirtualOptions {
    /// Highest output coefficient, inclusive, from −2 through +2.
    pub last_epsilon_power: i32,
    /// Decimal accuracy requested of the AMF source.
    pub source_digits: u32,
    /// Decimal accuracy requested of physical transport. Defaults to max(1, source_digits − 3).
    pub warm_digits: Option<u32>,
}

impl Default for FullVirtualOptions {
    fn default() -> Self {
        Self {
            last_epsilon_power: 0,
            source_digits: 12,
            warm_digits: None,
        }
    }
}

impl FullVirtualOptions {
    /// Resolve optional request fields for the selected scalar source. An explicit
    /// precision is always preserved and checked against the measured source.
    pub fn for_source(
        last_epsilon_power: i32,
        source_digits: Option<u32>,
        warm_digits: Option<u32>,
        published: bool,
    ) -> Self {
        // The ancillary fits verify five digits at scalar ε² and two at
        // scalar ε³. The virtual numerator can require one additional order.
        let default_digits = match (published, last_epsilon_power) {
            (false, _) => Self::default().source_digits,
            (true, 1) => 5,
            (true, 2) => 2,
            (true, _) => 6,
        };
        Self {
            last_epsilon_power,
            source_digits: source_digits.unwrap_or(default_digits),
            warm_digits,
        }
    }

    /// Validate without generating diagrams, compiling a kernel, or opening a cache.
    pub fn validate(&self) -> Result<(), String> {
        self.profiles().map(|_| ())
    }

    fn profiles(&self) -> Result<(FlowOptions, FlowOptions), String> {
        if !(-2..=2).contains(&self.last_epsilon_power) {
            return Err("last_epsilon_power must lie between −2 and +2".into());
        }
        let warm_digits = self
            .warm_digits
            .unwrap_or(self.source_digits.saturating_sub(3).max(1));
        check_warm_digits(warm_digits, self.source_digits)?;
        let source = FlowOptions {
            digits: self.source_digits,
            workers: 1,
            ..Default::default()
        };
        let warm = FlowOptions {
            digits: warm_digits,
            guard_digits: 6,
            workers: 1,
            ..Default::default()
        };
        for options in [&source, &warm] {
            options.validate().map_err(|e| e.to_string())?;
            Precision::decimal(options.digits + options.guard_digits).map_err(|e| e.to_string())?;
        }
        Ok((source, warm))
    }
}

fn check_warm_digits(warm: u32, source: u32) -> Result<(), String> {
    if warm == 0 || warm > source {
        return Err("digits must satisfy 1 ≤ warm_digits ≤ source_digits".into());
    }
    Ok(())
}

/// Measured preparation costs and the verified accuracy of the common scalar source.
#[derive(Clone, Serialize)]
pub struct FullVirtualPreparation {
    pub channel: Channel,
    pub anchor: Invariants,
    pub last_epsilon_power: i32,
    pub highest_master_power: i32,
    pub master_count: usize,
    pub source: BankSource,
    /// Exact rational scalar chart underlying the reported binary64 event anchor.
    pub scalar_anchor_coordinates: [String; 5],
    pub scalar_anchor_higgs_mass_squared: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub published_measurements: Option<serde_json::Value>,
    /// True when the entire chart-specific boundary record was restored.
    pub boundary_cache_hit: bool,
    pub source_digits: u32,
    pub warm_digits: u32,
    pub source_verified_digits: u32,
    pub source_working_bits: u32,
    pub diagram_compilation_seconds: f64,
    pub anchor_projection_seconds: f64,
    pub physical_connection_seconds: f64,
    pub scalar_geometry_seconds: f64,
    pub scalar_derivative_seconds: f64,
    pub restored_derivative_rows: usize,
    /// The exact transport-kernel preparation was reopened from a portable disk record.
    pub kernel_cache_hit: bool,
    /// Independently compiled scalar kernels after exact crossing equivalences.
    pub compiled_kernels: usize,
    /// Labelled closed scalar subsystems covered by the prepared kernels.
    pub closed_subsystems: usize,
    pub kernel_cache_key: Option<String>,
    pub kernel_preparation_seconds: f64,
    /// Includes source acquisition and compilation of the numerical transport kernel.
    pub bank_preparation_seconds: f64,
    pub amf_seconds: f64,
}

#[derive(Serialize)]
pub struct FullVirtualResult {
    pub invariants: Invariants,
    /// Exact scalar endpoint corresponding to this event's displacement.
    pub scalar_target_coordinates: [String; 5],
    #[serde(flatten)]
    pub amplitude: FullVirtual,
    pub coupling_scheme: &'static str,
    pub preparation: FullVirtualPreparation,
    /// True when the verified source values were returned at their exact anchor.
    pub exact_source_lookup: bool,
    pub transport_working_bits: u32,
    /// Includes construction of a first-use causal domain and certification of this route.
    pub path_setup_seconds: f64,
    pub warm_digits: u32,
    pub waypoints: Vec<ComplexWaypoint>,
    pub route: FullVirtualRoute,
}

/// Generated spin/colour diagrams and one verified RustFlow scalar bank in the
/// complete five-dimensional physical chart at the anchor's exact squared mass ratio.
pub struct FullVirtualCalculator {
    process: VirtualProcess,
    bank: EventBank,
    scalar_anchor: BankPoint,
    scalar_directions: Vec<[Rational; 5]>,
    masters: Vec<ScalarSector>,
    event_anchor: BankPoint,
    causal_domain: OnceLock<Result<CausalDomain, String>>,
    warm: FlowOptions,
    preparation: FullVirtualPreparation,
}

fn projection<'a>(
    process: &'a VirtualProcess,
    point: &'a PhaseSpacePoint,
    last: i32,
    table: Option<&PointReductionTable>,
) -> Result<VirtualProjection<'a>, String> {
    match table {
        Some(rows) => process.project_at_with_table(point, last, rows),
        None => process.project_at(point, last),
    }
}

struct TransportPath {
    end: [Rational; 5],
    waypoints: Vec<Vec<Complex<Rational>>>,
}

impl TransportPath {
    fn new(
        anchor: &BankPoint,
        target: &BankPoint,
        waypoints: &[ComplexWaypoint],
    ) -> Result<Self, String> {
        if target.higgs_mass_squared != anchor.higgs_mass_squared {
            return Err(
                "target and anchor must have the same exact (mh/mt)² in the physical chart".into(),
            );
        }
        // PhysicalConnection::standard uses five unit directions. Its evaluate()
        // takes displacements; subtract the exact anchor after converting each input.
        let end = std::array::from_fn(|j| &target.coordinates[j] - &anchor.coordinates[j]);
        let mut path = Vec::with_capacity(waypoints.len());
        for (i, waypoint) in waypoints.iter().enumerate() {
            let mut displacement = Vec::with_capacity(5);
            for (j, &[re, im]) in waypoint.iter().enumerate() {
                let exact = |x| {
                    rug::Rational::from_f64(x)
                        .map(Rational::from)
                        .ok_or_else(|| {
                            format!("waypoint {}, coordinate {} must be finite", i + 1, j + 1)
                        })
                };
                displacement.push(Complex::new(
                    exact(re)? - &anchor.coordinates[j],
                    exact(im)?,
                ));
            }
            path.push(displacement);
        }
        Ok(Self {
            end,
            waypoints: path,
        })
    }
}

fn check_depth(required: i32, prepared: i32) -> Result<(), String> {
    if required > prepared {
        return Err(format!(
            "this event requires scalar coefficients through ε^{required}, but the anchor prepared ε^{prepared}"
        ));
    }
    Ok(())
}

fn validate_published_anchor(input: &BankPoint, source: &BankPoint) -> Result<(), String> {
    for (a, b) in input
        .coordinates
        .iter()
        .chain([&input.higgs_mass_squared])
        .zip(
            source
                .coordinates
                .iter()
                .chain([&source.higgs_mass_squared]),
        )
    {
        let (a, b) = (a.to_f64(), b.to_f64());
        if (a - b).abs() > 64.0 * f64::EPSILON * a.abs().max(b.abs()).max(1.) {
            return Err("published_boundary requires the five invariants and Higgs/top mass ratio of the fixed Buccioni ancillary anchor".into());
        }
    }
    Ok(())
}

fn chart_point(point: &PhaseSpacePoint) -> Result<BankPoint, String> {
    let invariants = point.invariants();
    if invariants.signed_volume == 0.0 {
        // The binary64 volume can round to zero after a boost. Reject only a
        // genuine rank loss of the four supplied binary64 external momenta.
        let entries = point.momenta()[..4]
            .iter()
            .flatten()
            .map(|&v| {
                rug::Rational::from_f64(v)
                    .map(Rational::from)
                    .ok_or("non-finite momentum")
            })
            .collect::<Result<Vec<_>, _>>()?;
        if Matrix::from_linear(entries, 4, 4, Q)?.rank() < 4 {
            return Err(
                "the full-channel projection requires four linearly independent external momenta"
                    .into(),
            );
        }
    }
    if invariants.higgs_mass_squared <= 0.0 {
        return Err("the squared mass ratio must be positive in the binary64 chart".into());
    }
    BankPoint::from_point(point).map_err(|e| e.to_string())
}

fn check_table(
    at: &BankPoint,
    channel: Channel,
    table: Option<&PointReductionTable>,
) -> Result<(), String> {
    if let Some(t) = table {
        t.check_channel(channel)?;
        if t.point() != at {
            return Err(
                "the supplied modular reduction table belongs to a different exact point".into(),
            );
        }
    }
    Ok(())
}

impl FullVirtualCalculator {
    /// Check the chart, exact mass ratio and waypoint coordinates before preparing a bank.
    pub fn validate_path(
        anchor: &PhaseSpacePoint,
        target: &PhaseSpacePoint,
        waypoints: &[ComplexWaypoint],
    ) -> Result<(), String> {
        TransportPath::new(&chart_point(anchor)?, &chart_point(target)?, waypoints).map(|_| ())
    }

    /// Prepare one channel at an explicitly supplied physical anchor. A supplied
    /// reduction table must cover every signed target at precisely that anchor.
    /// A cache directory persists verified source values, errors and AMF checkpoints.
    pub fn prepare(
        channel: Channel,
        anchor: &PhaseSpacePoint,
        options: FullVirtualOptions,
        boundary_cache: Option<&Path>,
        anchor_table: Option<&PointReductionTable>,
    ) -> Result<Self, String> {
        Self::prepare_with_source(
            channel,
            anchor,
            options,
            FullVirtualSource::NativeAmf { boundary_cache },
            anchor_table,
        )
    }

    /// Prepare a full channel using native AMF or explicitly supplied
    /// measured scalar values at the Buccioni ancillary point.
    pub fn prepare_with_source(
        channel: Channel,
        anchor: &PhaseSpacePoint,
        options: FullVirtualOptions,
        source_kind: FullVirtualSource<'_>,
        anchor_table: Option<&PointReductionTable>,
    ) -> Result<Self, String> {
        let (source, warm) = options.profiles()?;
        let at = chart_point(anchor)?;
        check_table(&at, channel, anchor_table)?;
        let scalar_point = match source_kind {
            FullVirtualSource::NativeAmf { .. } => at.clone(),
            FullVirtualSource::Buccioni { directory, .. } => {
                let exact = PublishedBoundary::point();
                validate_published_anchor(&at, &exact)?;
                for name in ["config", "calc.wl", "results"] {
                    let path = directory.join(name);
                    std::fs::File::open(&path)
                        .map_err(|e| format!("published scalar input {}: {e}", path.display()))?;
                }
                exact
            }
        };
        let t = Instant::now();
        let process = VirtualProcess::new(channel)?;
        let diagram_compilation_seconds = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let weights = projection(&process, anchor, options.last_epsilon_power, anchor_table)?;
        let depth = weights.highest_master_power_needed();
        let master_order = weights.master_order().to_vec();
        drop(weights);
        let anchor_projection_seconds = t.elapsed().as_secs_f64();
        let connection_cache = match source_kind {
            FullVirtualSource::NativeAmf { boundary_cache } => boundary_cache,
            FullVirtualSource::Buccioni {
                connection_cache, ..
            } => connection_cache,
        };
        let connection = match connection_cache {
            Some(directory) => {
                PhysicalConnection::standard_cached(directory, &process.catalog, scalar_point)
            }
            None => PhysicalConnection::standard(&process.catalog, scalar_point),
        }
        .map_err(|e| e.to_string())?;
        if connection.masters != master_order {
            return Err(
                "anchor projection differs from the generic five-dimensional master basis".into(),
            );
        }
        let physical_connection_seconds = connection.construction.as_secs_f64();
        let scalar_anchor = connection.anchor.clone();
        let scalar_directions = connection.directions.clone();
        let scalar_geometry_seconds = connection.scalar_geometry.as_secs_f64();
        let scalar_derivative_seconds = connection.scalar_derivatives.as_secs_f64();
        let restored_derivative_rows = connection.restored_derivative_rows;
        let ctx = RunContext::default();
        let t = Instant::now();
        let mut published_measurements = None;
        let (bank, hit) = match source_kind {
            FullVirtualSource::NativeAmf { boundary_cache } => EventBank::native(channel, connection, &process.catalog, boundary_cache, depth, &source, &ctx),
            FullVirtualSource::Buccioni { directory, .. } => {
                let padded = depth + connection.epsilon_shear.iter().copied().max().unwrap_or(0);
                let mut data = PublishedBoundary::load(directory, &master_order, padded)
                    .map_err(|e| format!("published scalar source through ε^{padded} (event needs ε^{depth} before the connection shear): {e}"))?;
                let available = data.ordered.iter().map(|s| s.verified_digits.unwrap_or(0)).min().unwrap_or(0);
                if available < source.digits {
                    return Err(format!("published scalar source verifies {available} decimal digits through ε^{padded}; requested {} digits", source.digits));
                }
                published_measurements = Some(std::mem::take(&mut data.report));
                EventBank::supplied(channel, connection, &process.catalog, data, depth, &source, &ctx)
                    .map(|b| (b, false))
            }
        }
        .map_err(|e| e.to_string())?;
        let (provenance, prep) = bank.preparation();
        let (compiled_kernels, closed_subsystems) = bank.kernel_counts();
        if prep.source_verified_digits < source.digits {
            return Err(format!(
                "scalar source verified {} decimal digits against a request for {}",
                prep.source_verified_digits, source.digits
            ));
        }
        let preparation = FullVirtualPreparation {
            channel,
            anchor: anchor.invariants(),
            last_epsilon_power: options.last_epsilon_power,
            highest_master_power: depth,
            master_count: master_order.len(),
            source: provenance,
            scalar_anchor_coordinates: scalar_anchor.coordinates.each_ref().map(|q| q.to_string()),
            scalar_anchor_higgs_mass_squared: scalar_anchor.higgs_mass_squared.to_string(),
            published_measurements,
            boundary_cache_hit: hit,
            source_digits: source.digits,
            warm_digits: warm.digits,
            source_verified_digits: prep.source_verified_digits,
            source_working_bits: prep.source_bits,
            diagram_compilation_seconds,
            anchor_projection_seconds,
            physical_connection_seconds,
            scalar_geometry_seconds,
            scalar_derivative_seconds,
            restored_derivative_rows,
            kernel_cache_hit: prep.kernel_cache_hit,
            compiled_kernels,
            closed_subsystems,
            kernel_cache_key: prep.kernel_cache_key.clone(),
            kernel_preparation_seconds: prep.physical_connection.as_secs_f64(),
            bank_preparation_seconds: t.elapsed().as_secs_f64(),
            amf_seconds: prep.amf.as_secs_f64(),
        };
        Ok(Self {
            process,
            bank,
            scalar_anchor,
            scalar_directions,
            masters: master_order,
            event_anchor: at,
            causal_domain: OnceLock::new(),
            warm,
            preparation,
        })
    }

    pub fn preparation(&self) -> &FullVirtualPreparation {
        &self.preparation
    }

    /// Evaluate all 16 helicities along a straight path from the anchor.
    pub fn evaluate(
        &self,
        point: &PhaseSpacePoint,
        mu_squared: f64,
    ) -> Result<FullVirtualResult, String> {
        self.evaluate_with(point, mu_squared, FullVirtualEvaluation::default())
    }

    /// Evaluate all helicities along a prescribed contour from the same fixed
    /// anchor. A supplied modular table is used strictly at the event. An
    /// incomplete table, a failed path or insufficient scalar depth is an error.
    pub fn evaluate_with(
        &self,
        point: &PhaseSpacePoint,
        mu_squared: f64,
        event: FullVirtualEvaluation<'_>,
    ) -> Result<FullVirtualResult, String> {
        self.evaluate_shared(point, mu_squared, event, |_, _, _| Ok(()))
            .map(|(full, ())| full)
    }

    /// Complete inclusive CDR single and all fixed-helicity HV poles using
    /// one physical scalar solve. The additional density contracts the same
    /// 164 labelled one-loop diagrams and honours the event's strict table.
    pub fn full_gluon_poles_with_cdr(
        &self,
        point: &PhaseSpacePoint,
        mu_squared: f64,
        event: FullVirtualEvaluation<'_>,
    ) -> Result<crate::two_loop_ir::full_gluon::FullGluonPoles, String> {
        use crate::two_loop_ir::full_gluon::full_gluon_poles_from_virtual;
        if self.preparation.channel != Channel::Gg || self.preparation.last_epsilon_power < 1 {
            return Err(
                "native CDR poles require a gg calculator prepared through one-loop epsilon^1"
                    .into(),
            );
        }
        let (full, hard) =
            self.evaluate_shared(point, mu_squared, event, |amplitude, at, values| {
                let weights = self.process.project_cdr_at(point, event.reduction_table)?
                .with_numerator_tolerance(
                    amplitude
                        .diagnostics
                        .numerator_accuracy
                        .requested_relative_tolerance,
                )?;
                check_depth(
                    weights.highest_master_power(),
                    self.preparation.highest_master_power,
                )?;
                weights.hard_from_solution(
                    at,
                    &self.masters,
                    values,
                    &amplitude.diagnostics.master_source,
                    amplitude,
                )
            })?;
        let mut poles =
            full_gluon_poles_from_virtual(point, &full, Some(hard.cdr_hard_epsilon_one))?;
        let mixing = &poles.native_one_loop_source.as_ref().ok_or("missing native gluon colour uncertainties")?
            .single_finite_colour_mixing.spin_sum;
        poles.native_cdr_single_uncertainty = Some(hard.single_uncertainty(mixing));
        poles.native_cdr_hard = Some(hard);
        Ok(poles)
    }

    fn evaluate_shared<T>(
        &self,
        point: &PhaseSpacePoint,
        mu_squared: f64,
        event: FullVirtualEvaluation<'_>,
        extra: impl FnOnce(
            &FullVirtual,
            &BankPoint,
            &crate::transport::MasterSolution,
        ) -> Result<T, String>,
    ) -> Result<(FullVirtualResult, T), String> {
        if !mu_squared.is_finite() || mu_squared <= 0. {
            return Err("μ² must be finite and positive".into());
        }
        let mut warm = self.warm.clone();
        if let Some(digits) = event.warm_digits {
            check_warm_digits(digits, self.preparation.source_digits)?;
            warm.digits = digits;
        }
        let path_start = Instant::now();
        let target = chart_point(point)?;
        check_table(&target, self.preparation.channel, event.reduction_table)?;
        event.validate_route()?;
        // The physical event fixes the displacement. The published source
        // retains its exact rational origin, even when that origin needs
        // rounding to construct binary64 external four-momenta.
        let delta = TransportPath::new(&self.event_anchor, &target, &[])?.end;
        let scalar_anchor = &self.scalar_anchor;
        let scalar_target = scalar_anchor
            .displaced(&self.scalar_directions, &delta)
            .map_err(|e| e.to_string())?;
        let (waypoints, route) = if !event.waypoints.is_empty() {
            (
                event.waypoints.to_vec(),
                FullVirtualRoute::ExplicitWaypoints {
                    prescribed_waypoints: event.waypoints.len(),
                },
            )
        } else if scalar_anchor == &scalar_target {
            (Vec::new(), FullVirtualRoute::ExactAnchor)
        } else {
            let domain = self
                .causal_domain
                .get_or_init(|| CausalDomain::new(&self.process.catalog).map_err(|e| e.to_string()))
                .as_ref()
                .map_err(Clone::clone)?;
            let certified = match event.causal_height {
                Some(height) => domain.route(scalar_anchor, &scalar_target, height),
                None => domain.certify_real(scalar_anchor, &scalar_target),
            }
            .map_err(|e| e.to_string())?;
            let route = match event.causal_height {
                Some(height) => FullVirtualRoute::CertifiedCausal {
                    height,
                    checked_surfaces: certified.checked_surfaces,
                    subdivisions: certified.subdivisions,
                },
                None => FullVirtualRoute::CertifiedReal {
                    checked_surfaces: certified.checked_surfaces,
                    subdivisions: certified.subdivisions,
                },
            };
            (certified.waypoints, route)
        };
        let path = TransportPath::new(scalar_anchor, &scalar_target, &waypoints)?;
        let path_setup_seconds = path_start.elapsed().as_secs_f64();
        let weights = projection(
            &self.process,
            point,
            self.preparation.last_epsilon_power,
            event.reduction_table,
        )?
        .with_numerator_tolerance(
            10.0_f64
                .powf(-f64::from(warm.digits))
                .max(f64::from_bits(1)),
        )?;
        check_depth(
            weights.highest_master_power_needed(),
            self.preparation.highest_master_power,
        )?;
        if weights.master_order() != self.masters {
            return Err("event projection differs from the prepared master basis".into());
        }
        let t = Instant::now();
        let masters = self
            .bank
            .evaluate(&path.end, &path.waypoints, &warm, &RunContext::default())
            .map_err(|e| format!("transport from the fixed physical anchor failed: {e}"))?;
        let seconds = t.elapsed().as_secs_f64();
        let mut amplitude = weights.assemble(&self.masters, &masters, mu_squared)?;
        amplitude.diagnostics.master_transport_seconds = seconds;
        let exact_source_lookup = target == self.event_anchor && masters.diagnostics.steps == 0;
        amplitude.diagnostics.master_source = match (self.preparation.source, exact_source_lookup) {
            (BankSource::NativeAmf { .. }, true) => "native RustFlow +i0 AMF source at the exact anchor",
            (BankSource::NativeAmf { .. }, false) => "physical RustFlow transport from the native +i0 AMF source",
            (BankSource::SuppliedMeasurements, true) => "Buccioni et al. finite-epsilon measurements at their exact ancillary anchor",
            (BankSource::SuppliedMeasurements, false) => "physical RustFlow transport from the Buccioni et al. finite-epsilon measurements",
        }.into();
        let extra = extra(&amplitude, &scalar_target, &masters)?;
        Ok((
            FullVirtualResult {
                invariants: point.invariants(),
                scalar_target_coordinates: scalar_target
                    .coordinates
                    .each_ref()
                    .map(|q| q.to_string()),
                amplitude,
                coupling_scheme: FULL_VIRTUAL_COUPLING_SCHEME,
                preparation: self.preparation.clone(),
                exact_source_lookup,
                transport_working_bits: masters.working_bits,
                path_setup_seconds,
                warm_digits: warm.digits,
                waypoints,
                route,
            },
            extra,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn published_source_requires_its_own_anchor_and_an_explicit_selection() {
        let exact = PublishedBoundary::point();
        let mut input = chart_point(&published_anchor().unwrap()).unwrap();
        assert!(validate_published_anchor(&input, &exact).is_ok());
        input.coordinates[0] += Rational::from((1, 1000));
        assert!(validate_published_anchor(&input, &exact).is_err());
        let dir = Path::new(".");
        assert!(matches!(
            FullVirtualSource::from_paths(Some(dir), Some(dir)),
            FullVirtualSource::Buccioni {
                connection_cache: Some(_),
                ..
            }
        ));
        assert!(matches!(
            FullVirtualSource::from_paths(None, None),
            FullVirtualSource::NativeAmf { .. }
        ));
    }

    #[test]
    fn explicit_waypoints_and_a_derived_route_are_distinct_requests() {
        let path = [[[1.0, 0.1]; 5]];
        let route = FullVirtualEvaluation {
            waypoints: &path,
            causal_height: Some(0.0002),
            ..Default::default()
        };
        assert!(route.validate_route().is_err());
        for height in [0.0, -0.2, f64::NAN, f64::INFINITY, f64::MAX] {
            assert!(
                FullVirtualEvaluation {
                    causal_height: Some(height),
                    ..Default::default()
                }
                .validate_route()
                .is_err()
            );
        }
        assert!(
            FullVirtualEvaluation {
                causal_height: Some(0.0002),
                ..Default::default()
            }
            .validate_route()
            .is_ok()
        );
    }

    #[test]
    fn validates_requested_orders_and_precision_before_preparation() {
        let mut options = FullVirtualOptions::default();
        assert_eq!(options.profiles().unwrap().1.digits, 9);
        let measured: serde_json::Value =
            serde_json::from_str(include_str!("../../benchmarks/master-bank.json")).unwrap();
        let fit = &measured["independent_published_82_master_source"]["minimum_digits_by_order"];
        for (power, expected) in [(-2, 6), (-1, 6), (0, 6), (1, 5), (2, 2)] {
            let implicit = FullVirtualOptions::for_source(power, None, None, true);
            assert_eq!(implicit.source_digits, expected);
            assert!(u64::from(implicit.source_digits) <= fit[(power + 3) as usize].as_u64().unwrap());
            implicit.validate().unwrap();
            assert_eq!(
                FullVirtualOptions::for_source(power, Some(12), None, true).source_digits,
                12
            );
        }
        assert_eq!(
            FullVirtualOptions::for_source(0, None, None, false).source_digits,
            12
        );
        assert_eq!(
            FullVirtualOptions::for_source(0, Some(12), None, true).source_digits,
            12
        );
        for order in [-3, 3] {
            options.last_epsilon_power = order;
            assert!(options.validate().is_err());
        }
        options.last_epsilon_power = 2;
        for (source, warm) in [(0, None), (12, Some(0)), (12, Some(13)), (u32::MAX, None)] {
            options.source_digits = source;
            options.warm_digits = warm;
            assert!(options.validate().is_err());
        }
        assert!(check_depth(3, 2).is_err());
        assert!(check_depth(-1, 2).is_ok());
    }

    #[test]
    fn waypoints_use_absolute_dimensionless_invariants_and_preserve_the_sheet() {
        let anchor = BankPoint {
            higgs_mass_squared: Rational::from((1, 2)),
            coordinates: [8, -2, -3, -4, -5].map(Rational::from),
        };
        let mut event = anchor.clone();
        event.coordinates[4] = Rational::from(-6);
        let mut w = [[8.5, -0.25], [-2., 0.], [-3., 0.], [-4., 0.], [-5.5, 0.5]];
        let path = TransportPath::new(&anchor, &event, &[w]).unwrap();
        assert_eq!(path.end, [0, 0, 0, 0, -1].map(Rational::from));
        assert_eq!(
            path.waypoints[0][0],
            Complex::new(Rational::from((1, 2)), Rational::from((-1, 4)))
        );
        assert_eq!(
            path.waypoints[0][4],
            Complex::new(Rational::from((-1, 2)), Rational::from((1, 2)))
        );
        w[2][1] = f64::NAN;
        assert!(TransportPath::new(&anchor, &event, &[w]).is_err());
        event.higgs_mass_squared = Rational::from((500000001, 1000000000));
        assert!(TransportPath::new(&anchor, &event, &[]).is_err());
    }

    #[test]
    fn rejects_a_threshold_anchor_before_generation() {
        let p = PhaseSpacePoint::new(
            [
                [1.5, 0., 0., 1.5],
                [1.5, 0., 0., -1.5],
                [1., 0., 0., 0.],
                [1., 0., 0., 0.],
                [1., 0., 0., 0.],
            ],
            1.,
            1.,
        )
        .unwrap();
        assert!(FullVirtualCalculator::validate_path(&p, &p, &[]).is_err());
    }
}
