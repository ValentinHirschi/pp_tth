//! A complete fixed-mass five-coordinate scalar vector assembled from its
//! closed derivative blocks and one labelled numerical boundary.
use crate::{
    families::ScalarSector,
    master_bank::{
        BankPoint, BankSource, BoundaryMeasurement, PhysicalConnection, PreparedBank, SectorCatalog,
    },
    transport::{MasterSolution, Preparation},
};
use std::{
    collections::{BTreeSet, VecDeque},
    path::Path,
    sync::Mutex,
    time::Duration,
};
use symbolica::prelude::{Complex, Rational};
use symbolica_amflow::{Error, FlowOptions, LaurentExpansion, Precision, Result, RunContext};

#[path = "blocked_bank/merge.rs"]
mod merge;
#[cfg(test)]
mod tests;

/// Geometry of the original complete labelled chart. Each resident numerical
/// kernel retains just the exact equations of its representative closure.
pub struct BlockChart {
    pub anchor: BankPoint,
    pub masters: Vec<ScalarSector>,
    pub directions: Vec<[Rational; 5]>,
    pub epsilon_shear: Vec<i32>,
    pub construction: Duration,
    pub scalar_geometry: Duration,
    pub scalar_derivatives: Duration,
    pub restored_derivative_rows: usize,
    pub restored_projected_system: bool,
}

struct Image {
    positions: Vec<usize>,
    axes: [usize; 5],
    point: BankPoint,
    series: Vec<LaurentExpansion>,
}

struct Runtime {
    bank: PreparedBank,
    current_image: usize,
}

struct Block {
    images: Vec<Image>,
    runtime: Mutex<Runtime>,
}

/// A complete ordered one-loop master vector. Independent external exchanges
/// transform the source, endpoint, all complex waypoints and column labels.
/// Calls may share this object; each compiled kernel switches its own source
/// under a lock while other derivative closures remain independent.
pub struct BlockedBank {
    pub connection: BlockChart,
    pub groups: Vec<BoundaryMeasurement>,
    blocks: Vec<Block>,
    prep: Preparation,
    source: BankSource,
    last: i32,
    comparison_bits: u32,
}

impl BlockedBank {
    pub fn prepare_supplied(
        connection: PhysicalConnection,
        catalog: &SectorCatalog,
        at: &BankPoint,
        order: &[ScalarSector],
        series: Vec<LaurentExpansion>,
        last: i32,
        options: &FlowOptions,
        ctx: &RunContext,
    ) -> Result<Self> {
        if at != &connection.anchor || order != connection.masters || series.len() != order.len() {
            return Err(Error::InvalidInput("supplied source differs from the complete physical chart or its ordered scalar basis".into()));
        }
        Self::bind(
            connection,
            catalog,
            series,
            last,
            options,
            ctx,
            Duration::ZERO,
            Vec::new(),
            BankSource::SuppliedMeasurements,
        )
    }

    /// Solve the global native +i0 AMF anchor once. The same verified corner
    /// cache, group solves and finite-regulator checkpoints as the single-bank
    /// API feed every retained and exchanged scalar. The flag identifies a
    /// restoration of all required columns from native corner measurements.
    /// The optional directory stores those measurements and the AMF sample
    /// checkpoints. `PhysicalConnection::standard_cached` supplies the
    /// directory for portable differential kernels.
    pub fn prepare_native(
        connection: PhysicalConnection,
        catalog: &SectorCatalog,
        directory: Option<&Path>,
        last: i32,
        options: &FlowOptions,
        ctx: &RunContext,
    ) -> Result<(Self, bool)> {
        Self::check_chart(&connection, last)?;
        options.validate()?;
        ctx.cancellation.check()?;
        let padded = last
            .checked_add(connection.epsilon_shear.iter().copied().max().unwrap_or(0))
            .ok_or_else(|| Error::Limit("Laurent depth overflow".into()))?;
        let mut source_options = options.clone();
        if let Some(dir) = directory {
            source_options
                .cache_directory
                .get_or_insert_with(|| dir.join("amf-systems"));
            source_options
                .sample_cache_directory
                .get_or_insert_with(|| dir.join("amf-samples"));
        }
        let source = connection.source_plan.solve(
            &connection.anchor.higgs_mass_squared,
            &connection.anchor.coordinates,
            padded,
            &source_options,
            ctx,
        )?;
        let hit = !source.groups.is_empty()
            && source
                .groups
                .iter()
                .all(|g| g.reused_columns == g.master_count);
        let bank = Self::bind(
            connection,
            catalog,
            source.ordered,
            last,
            options,
            ctx,
            if hit { Duration::ZERO } else { source.wall },
            source.groups,
            BankSource::NativeAmf { restored: hit },
        )?;
        Ok((bank, hit))
    }

    fn check_chart(c: &PhysicalConnection, last: i32) -> Result<()> {
        if last < -2 || c.masters.is_empty() || !c.has_absolute_five_coordinates() {
            return Err(Error::InvalidInput("a blocked bank requires the five fixed-mass absolute Mandelstam coordinates and a Laurent window starting at -2".into()));
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn bind(
        connection: PhysicalConnection,
        catalog: &SectorCatalog,
        series: Vec<LaurentExpansion>,
        last: i32,
        options: &FlowOptions,
        ctx: &RunContext,
        amf: Duration,
        groups: Vec<BoundaryMeasurement>,
        source: BankSource,
    ) -> Result<Self> {
        Self::check_chart(&connection, last)?;
        options.validate()?;
        ctx.cancellation.check()?;
        let comparison_bits = series.iter().map(|s| s.working_bits).max().unwrap_or(0);
        let mut components = VecDeque::from(connection.closed_subsystems(catalog)?);
        let mut blocks = Vec::new();
        let mut seen = BTreeSet::new();
        let mut prep = Preparation {
            amf,
            physical_connection: Duration::ZERO,
            kernel_cache_hit: true,
            kernel_cache_key: None,
            source_verified_digits: u32::MAX,
            source_bits: u32::MAX,
            fit_samples: 0,
            validation_samples: 0,
            refinements: 0,
        };
        let mut keys = Vec::new();
        while let Some((positions, part)) = components.pop_front() {
            let representative = part.masters.clone();
            let mut permutations = vec![(positions, false, false)];
            for (beams, top_pair) in [(true, false), (false, true), (true, true)] {
                let Some(map) = catalog.exchanged_columns(
                    &representative,
                    &connection.masters,
                    beams,
                    top_pair,
                ) else {
                    continue;
                };
                let mut sorted = map.clone();
                sorted.sort_unstable();
                if let Some(i) = components
                    .iter()
                    .position(|(indices, _)| indices == &sorted)
                {
                    components.remove(i);
                    permutations.push((map, beams, top_pair));
                }
            }
            let mut images = Vec::new();
            for (positions, beams, top_pair) in permutations {
                seen.extend(&positions);
                let rows = positions.iter().map(|&i| series[i].clone()).collect();
                images.push(Image {
                    positions,
                    axes: BankPoint::exchanged_axes(beams, top_pair),
                    point: connection.anchor.exchanged(beams, top_pair),
                    series: rows,
                });
            }
            let mut bank = part.prepare_supplied(
                &connection.anchor,
                &representative,
                images[0].series.clone(),
                last,
                options,
                ctx,
            )?;
            prep.physical_connection += bank.preparation().physical_connection;
            prep.kernel_cache_hit &= bank.preparation().kernel_cache_hit;
            if let Some(k) = &bank.preparation().kernel_cache_key {
                keys.push(k.clone());
            }
            for (i, image) in images.iter().enumerate() {
                if i > 0 {
                    bank.set_validated_block_image(&image.point, image.series.clone())?;
                }
                let measured = bank.preparation();
                prep.source_verified_digits = prep
                    .source_verified_digits
                    .min(measured.source_verified_digits);
                prep.source_bits = prep.source_bits.min(measured.source_bits);
                prep.fit_samples = prep.fit_samples.max(measured.fit_samples);
                prep.validation_samples = prep.validation_samples.max(measured.validation_samples);
                prep.refinements = prep.refinements.max(measured.refinements);
            }
            let current_image = images.len() - 1;
            blocks.push(Block {
                images,
                runtime: Mutex::new(Runtime {
                    bank,
                    current_image,
                }),
            });
        }
        if seen != (0..connection.masters.len()).collect() {
            return Err(Error::IncompleteReduction(
                "closed scalar kernels do not cover the complete ordered basis".into(),
            ));
        }
        if keys.len() == blocks.len() {
            let mut digest = blake3::Hasher::new();
            digest.update(b"pp_tth ordered block kernels v1\0");
            digest.update(&(blocks.len() as u64).to_le_bytes());
            for (key, block) in keys.iter().zip(&blocks) {
                digest.update(&(key.len() as u64).to_le_bytes());
                digest.update(key.as_bytes());
                digest.update(&(block.images.len() as u64).to_le_bytes());
                for image in &block.images {
                    digest.update(&(image.positions.len() as u64).to_le_bytes());
                    for &i in &image.positions {
                        digest.update(&(i as u64).to_le_bytes());
                    }
                    for &a in &image.axes {
                        digest.update(&[a as u8]);
                    }
                }
            }
            prep.kernel_cache_key = Some(format!("blocks-{}", digest.finalize().to_hex()));
        }
        let summary = BlockChart {
            anchor: connection.anchor,
            masters: connection.masters,
            directions: connection.directions,
            epsilon_shear: connection.epsilon_shear,
            construction: connection.construction,
            scalar_geometry: connection.scalar_geometry,
            scalar_derivatives: connection.scalar_derivatives,
            restored_derivative_rows: connection.restored_derivative_rows,
            restored_projected_system: connection.restored_projected_system,
        };
        Ok(Self {
            connection: summary,
            groups,
            blocks,
            prep,
            source,
            last,
            comparison_bits,
        })
    }

    pub fn source_provenance(&self) -> BankSource {
        self.source
    }
    /// A kernel cache hit requires every representative to be restored. The
    /// `blocks-` fingerprint binds their ordered portable keys and all image
    /// permutations. Each representative has its own portable cache record.
    pub fn preparation(&self) -> &Preparation {
        &self.prep
    }
    pub fn compiled_kernels(&self) -> usize {
        self.blocks.len()
    }
    pub fn closed_subsystems(&self) -> usize {
        self.blocks.iter().map(|b| b.images.len()).sum()
    }

    /// Absolute event on the same fixed-mass chart, on a straight real path.
    /// [`crate::transport::CausalDomain::certify_real`] checks the physical
    /// chamber of this segment. The complete virtual calculator performs this
    /// check when choosing its default route.
    pub fn evaluate_at(
        &self,
        target: &BankPoint,
        options: &FlowOptions,
        ctx: &RunContext,
    ) -> Result<MasterSolution> {
        if target.higgs_mass_squared != self.connection.anchor.higgs_mass_squared {
            return Err(Error::InvalidInput(
                "the target Higgs mass differs from the block anchor".into(),
            ));
        }
        let end = target
            .coordinates
            .iter()
            .zip(&self.connection.anchor.coordinates)
            .map(|(x, x0)| x - x0)
            .collect::<Vec<_>>();
        self.evaluate(&end, &[], options, ctx)
    }

    /// All target and waypoint components are displacements from the original
    /// physical anchor in (s,t13,t14,t23,t24), just as in `PreparedBank`.
    /// Overlapping scalar values must agree within their summed numerical
    /// transport errors before their total error envelopes are merged. The
    /// diagnostics sum accepted and rejected charts and report the least
    /// working precision across the contributing blocks.
    pub fn evaluate(
        &self,
        end: &[Rational],
        waypoints: &[Vec<Complex<Rational>>],
        options: &FlowOptions,
        ctx: &RunContext,
    ) -> Result<MasterSolution> {
        if end.len() != 5 || waypoints.iter().any(|w| w.len() != 5) {
            return Err(Error::InvalidInput("a closed scalar chart needs five real endpoint and five complex waypoint coordinates".into()));
        }
        options.validate()?;
        ctx.cancellation.check()?;
        let p = Precision {
            bits: self.comparison_bits,
        };
        let mut merged = merge::Merged::new(self.connection.masters.len(), self.last, p)?;
        for block in &self.blocks {
            let mut runtime = block
                .runtime
                .lock()
                .map_err(|_| Error::Numerical("closed scalar kernel lock poisoned".into()))?;
            for (i, image) in block.images.iter().enumerate() {
                ctx.cancellation.check()?;
                if runtime.current_image != i {
                    runtime
                        .bank
                        .set_validated_block_image(&image.point, image.series.clone())?;
                    runtime.current_image = i;
                }
                let target = image.axes.map(|a| end[a].clone());
                let path = waypoints
                    .iter()
                    .map(|z| image.axes.iter().map(|&a| z[a].clone()).collect())
                    .collect::<Vec<_>>();
                let solution = runtime.bank.evaluate(&target, &path, options, ctx)?;
                merged.add(&image.positions, &solution)?;
            }
        }
        merged.finish(options.digits)
    }
}
