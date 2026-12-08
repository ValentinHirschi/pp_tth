//! Verified AMF boundary reuse across calculator instances and processes.

use super::*;
use std::fs::{self, OpenOptions};
use std::path::Path;
use symbolica_amflow::RustFlowCache;
use symbolica_amflow::transport_cache::{
    BoundaryAccuracy, BoundaryIdentity, CachedBoundary, CachedPoint, EpsilonRange, PointKind,
};

impl MasslessBubble {
    /// Restore a boundary for the exact system, timelike point, sheet, measure
    /// and requested precision, or solve it by AMF and persist the verified result.
    /// The boolean records a cache hit. Use one cache directory per application.
    pub fn prepare_cached(
        anchor_x: Rational,
        directory: &Path,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<(Self, bool)> {
        if anchor_x <= Rational::from(0)
            || options.digits == 0
            || options.recursion != RecursionMode::Amf
            || options.prescription != Prescription::PlusI0
            || options.dimension != 4
        {
            return Err(Error::InvalidInput(
                "the cached bubble requires a positive timelike anchor, AMF, +i0 and D=4−2ε".into(),
            ));
        }
        let (s, family, system) = bubble_system()?;
        let source = BTreeMap::from([(s, Atom::num(anchor_x.clone()))]);
        let identity = BoundaryIdentity::with_algebraic_conditions(
            &system,
            &[Atom::var(symbol!("pp_tth::massless_bubble_11"))],
            &Atom::var(symbol!("pp_tth::dDk_over_i_pi_D_over_2")),
            Prescription::PlusI0,
            "timelike massless bubble, x=s_hat/mt^2>0",
            &[Atom::var(s)],
        )?;
        let kernel_key = identity.key().to_owned();
        let (masters, hit) = SharedMasters::cached_or_prepare(
            directory,
            identity,
            &source,
            &system,
            options,
            context,
            || {
                SharedMasters::prepare_with_cache(
                    &family,
                    &[Integral(vec![1, 1])],
                    source.clone(),
                    system.clone(),
                    options,
                    context,
                    Some((directory, &kernel_key)),
                )
            },
        )?;
        Ok((
            Self {
                s,
                anchor_x,
                masters,
            },
            hit,
        ))
    }
}

pub(super) fn lock_file(path: &Path) -> std::io::Result<std::fs::File> {
    let lock = OpenOptions::new()
        .read(true)
        .write(true)
        .create(true)
        .truncate(false)
        .open(path)?;
    lock.lock()?;
    Ok(lock)
}

impl SharedMasters {
    /// Bind validated measurements at a new exact point of the same
    /// path-independent kernel. The caller checks its physical chart, sheet
    /// and scalar labels before entering this numerical boundary layer.
    pub(crate) fn replace_boundary_at(
        &mut self,
        source: Coordinates,
        series: &[LaurentExpansion],
    ) -> Result<()> {
        if !source.keys().eq(self.source.keys()) {
            return Err(Error::InvalidInput(
                "replacement scalar boundary has different coordinate symbols".into(),
            ));
        }
        self.replace_boundary(series)?;
        self.source = source;
        Ok(())
    }

    /// Restore exactly the requested AMF anchor or compute and merge it into a RustFlow bank.
    /// Different master systems can solve concurrently. Published banks are readable without
    /// creating lock files. The cache codec validates source fingerprints, errors and precision.
    pub(crate) fn cached_or_prepare(
        directory: &Path,
        identity: BoundaryIdentity,
        source: &Coordinates,
        system: &AlgebraicKinematicSystem,
        options: &FlowOptions,
        context: &RunContext,
        solve: impl FnOnce() -> Result<Self>,
    ) -> Result<(Self, bool)> {
        Self::cached_or_prepare_window(
            directory, identity, source, system, options, context, FIRST, LAST, solve,
        )
    }

    /// Persist an explicitly sheared basis with its actual epsilon range.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn cached_or_prepare_window(
        directory: &Path,
        identity: BoundaryIdentity,
        source: &Coordinates,
        system: &AlgebraicKinematicSystem,
        options: &FlowOptions,
        context: &RunContext,
        first: i32,
        last: i32,
        solve: impl FnOnce() -> Result<Self>,
    ) -> Result<(Self, bool)> {
        let kernel_key = identity.key().to_owned();
        Self::cached_or_prepare_window_keyed(
            directory,
            identity,
            &kernel_key,
            source,
            system,
            options,
            context,
            first,
            last,
            solve,
        )
    }

    /// The exact numerical boundary always uses RustFlow's native identity.
    /// A verified projected chart can supply the separate portable kernel key.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn cached_or_prepare_window_keyed(
        directory: &Path,
        identity: BoundaryIdentity,
        kernel_key: &str,
        source: &Coordinates,
        system: &AlgebraicKinematicSystem,
        options: &FlowOptions,
        context: &RunContext,
        first: i32,
        last: i32,
        solve: impl FnOnce() -> Result<Self>,
    ) -> Result<(Self, bool)> {
        options.validate()?;
        context.cancellation.check()?;
        if options.recursion != RecursionMode::Amf
            || options.prescription != Prescription::PlusI0
            || options.dimension != 4
        {
            return Err(Error::InvalidInput(
                "ttH AMF cache requires +i0 and D=4−2ε".into(),
            ));
        }
        let range = EpsilonRange::new(first, last)?;
        let orders = (i64::from(last) - i64::from(first) + 1) as usize;
        let restore = || -> Result<Option<Self>> {
            let bank = RustFlowCache::load(directory)?;
            let Some(record) = bank.entries().iter().find(|record| {
                record.identity.key() == identity.key()
                    && record.kind == PointKind::Physical
                    && record.range == range
                    && record.accuracy.verified_digits() >= options.digits
                    && matches!(&record.point, CachedPoint::Exact(x) if x == source)
            }) else {
                return Ok(None);
            };
            let start = Instant::now();
            let stored =
                kernel_cache::prepare(system, first, last, Some((directory, kernel_key)), || {
                    system.prepare_connection(orders - 1, options.workers, context)
                })?;
            let kernel = AlgebraicKernel::from_prepared(&stored.connection);
            Ok(Some(Self {
                window: (first, last),
                kernel,
                prepared: stored.connection,
                source: source.clone(),
                values: record.coefficients.clone(),
                errors: record.accuracy.comparison_errors().to_vec(),
                prep: Preparation {
                    amf: Duration::ZERO,
                    physical_connection: start.elapsed(),
                    kernel_cache_hit: stored.hit,
                    kernel_cache_key: stored.key,
                    source_verified_digits: record.accuracy.verified_digits(),
                    source_bits: record.accuracy.working_bits(),
                    fit_samples: 0,
                    validation_samples: 0,
                    refinements: 0,
                },
            }))
        };
        if let Some(masters) = restore()? {
            return Ok((masters, true));
        }
        fs::create_dir_all(directory)?;
        let _system_lock = lock_file(&directory.join(format!("pp-tth-{}.lock", identity.key())))?;
        if let Some(masters) = restore()? {
            return Ok((masters, true));
        }
        let mut masters = solve()?;
        if &masters.source != source
            || masters.window != (first, last)
            || masters.prep.source_verified_digits < options.digits
        {
            return Err(Error::Accuracy(
                "AMF returned a different anchor, Laurent range, or insufficient verified digits"
                    .into(),
            ));
        }
        if masters.prep.kernel_cache_key.is_none() {
            // A caller may already have compiled this connection while solving
            // its boundary. Save that exact object without repeating its algebra.
            let start = Instant::now();
            let stored =
                kernel_cache::prepare(system, first, last, Some((directory, kernel_key)), || {
                    Ok(masters.prepared.clone())
                })?;
            masters.prep.kernel_cache_key = stored.key;
            masters.prep.physical_connection += start.elapsed();
        }
        let prep = masters.preparation();
        let accuracy = BoundaryAccuracy::supplied(
            prep.source_verified_digits,
            prep.source_bits,
            masters.errors.clone(),
            "dimensional Laurent series from independent RustFlow AMF sample and precision refinement",
        )?;
        let record = CachedBoundary {
            identity,
            point: CachedPoint::Exact(source.clone()),
            kind: PointKind::Physical,
            range,
            coefficients: masters.values.clone(),
            accuracy,
        };
        let _writer = lock_file(&directory.join("pp-tth-boundaries.lock"))?;
        let mut bank = RustFlowCache::load(directory)?;
        bank.insert(record)?;
        bank.save(directory)?;
        Ok((masters, false))
    }
}
