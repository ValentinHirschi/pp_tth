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
        let (masters, hit) = SharedMasters::cached_or_prepare(
            directory,
            identity,
            &source,
            &system,
            options,
            context,
            || {
                SharedMasters::prepare(
                    &family,
                    &[Integral(vec![1, 1])],
                    source.clone(),
                    system.clone(),
                    options,
                    context,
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

fn lock_file(path: &Path) -> Result<std::fs::File> {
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
        if options.digits == 0
            || options.recursion != RecursionMode::Amf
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
            let kernel = AlgebraicKernel::new(system, orders, options.workers, context)?;
            Ok(Some(Self {
                window: (first, last),
                kernel,
                source: source.clone(),
                values: record.coefficients.clone(),
                errors: record.accuracy.comparison_errors().to_vec(),
                prep: Preparation {
                    amf: Duration::ZERO,
                    physical_connection: start.elapsed(),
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
        let masters = solve()?;
        let prep = masters.preparation();
        if &masters.source != source
            || masters.window != (first, last)
            || prep.source_verified_digits < options.digits
        {
            return Err(Error::Accuracy(
                "AMF returned a different anchor, Laurent range, or insufficient verified digits"
                    .into(),
            ));
        }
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
