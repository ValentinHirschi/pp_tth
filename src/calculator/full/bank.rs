use crate::{
    blocked_bank::BlockedBank,
    families::Channel,
    master_bank::{BankSource, PhysicalConnection, PreparedBank, PublishedBoundary, SectorCatalog},
    transport::{MasterSolution, Preparation},
};
use std::path::Path;
use symbolica::prelude::{Complex, Rational};
use symbolica_amflow::{FlowOptions, Result, RunContext};

/// Both kernels propagate the same ordered scalar coefficients from one
/// verified physical source. In gg the closed subfamilies share pinches and
/// equivalent crossings, which permits their exact kernels to be cached separately.
pub(super) enum EventBank {
    Quark(PreparedBank),
    Gluon(BlockedBank),
}

impl EventBank {
    pub(super) fn native(
        channel: Channel,
        connection: PhysicalConnection,
        catalog: &SectorCatalog,
        directory: Option<&Path>,
        last: i32,
        options: &FlowOptions,
        ctx: &RunContext,
    ) -> Result<(Self, bool)> {
        match channel {
            Channel::Qqbar => match directory {
                Some(path) => connection.prepare_cached(path, last, options, ctx),
                None => connection.prepare(last, options, ctx).map(|b| (b, false)),
            }
            .map(|(b, hit)| (Self::Quark(b), hit)),
            Channel::Gg => {
                BlockedBank::prepare_native(connection, catalog, directory, last, options, ctx)
                    .map(|(b, hit)| (Self::Gluon(b), hit))
            }
        }
    }

    pub(super) fn supplied(
        channel: Channel,
        connection: PhysicalConnection,
        catalog: &SectorCatalog,
        data: PublishedBoundary,
        last: i32,
        options: &FlowOptions,
        ctx: &RunContext,
    ) -> Result<Self> {
        match channel {
            Channel::Qqbar => connection
                .prepare_supplied(&data.point, &data.masters, data.ordered, last, options, ctx)
                .map(Self::Quark),
            Channel::Gg => BlockedBank::prepare_supplied(
                connection,
                catalog,
                &data.point,
                &data.masters,
                data.ordered,
                last,
                options,
                ctx,
            )
            .map(Self::Gluon),
        }
    }

    pub(super) fn preparation(&self) -> (BankSource, &Preparation) {
        match self {
            Self::Quark(b) => (b.source_provenance(), b.preparation()),
            Self::Gluon(b) => (b.source_provenance(), b.preparation()),
        }
    }

    pub(super) fn kernel_counts(&self) -> (usize, usize) {
        match self {
            Self::Quark(_) => (1, 1),
            Self::Gluon(b) => (b.compiled_kernels(), b.closed_subsystems()),
        }
    }

    pub(super) fn evaluate(
        &self,
        end: &[Rational],
        waypoints: &[Vec<Complex<Rational>>],
        options: &FlowOptions,
        ctx: &RunContext,
    ) -> Result<MasterSolution> {
        match self {
            Self::Quark(b) => b.evaluate(end, waypoints, options, ctx),
            Self::Gluon(b) => b.evaluate(end, waypoints, options, ctx),
        }
    }
}
