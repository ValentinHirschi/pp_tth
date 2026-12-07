//! Reuse the same verified scalar across group covers, channels and physical charts.
//! For a single unit corner, scaling all its masses squared and invariants by λ
//! gives the genuine one-dimensional connection dI/dλ = (2−n−ε) I/λ.
//! Its λ=1 entry stores the physical shape of this particular Feynman polynomial.
use super::boundary::squared_intervals;
use crate::families::{Mass, ScalarSector};
use std::{
    collections::BTreeMap,
    fs::{self, OpenOptions},
    path::{Path, PathBuf},
};
use symbolica::prelude::*;
use symbolica_amflow::algebraic::AlgebraicKinematicSystem;
use symbolica_amflow::transport_cache::{
    BoundaryAccuracy, BoundaryIdentity, CachedBoundary, CachedPoint, EpsilonRange, PointKind,
};
use symbolica_amflow::{Error, LaurentExpansion, Prescription, Result, RustFlowCache};

pub(super) struct SourceCache {
    directory: PathBuf,
    identities: Vec<BoundaryIdentity>,
    source: CachedPoint,
    range: EpsilonRange,
    digits: u32,
}

impl SourceCache {
    pub fn new(
        directory: &Path,
        keys: &[ScalarSector],
        invariants: &[Rational; 7],
        last: i32,
        digits: u32,
    ) -> Result<Self> {
        let scale = symbol!("pp_tth::common_squared_scale");
        let eps = symbol!("pp_tth::bank_epsilon");
        let identities=keys.iter().map(|key|{
            let weight=Atom::num(2-key.masses.len() as i64)-Atom::var(eps);
            let system=AlgebraicKinematicSystem{epsilon:eps,roots:vec![],derivatives:BTreeMap::from([(scale,vec![vec![weight/Atom::var(scale)]])])};
            let masses=key.masses.iter().map(|m|match m{Mass::Zero=>"0".to_owned(),Mass::Top=>"1".to_owned(),Mass::Higgs=>invariants[1].to_string()}).collect::<Vec<_>>();
            let intervals=squared_intervals(key,invariants).into_iter().map(|s|s.to_string()).collect::<Vec<_>>();
            let domain=serde_json::json!({"schema":"ttH-native-scalar-amf-v1","label":key,"masses_squared":masses,"squared_intervals":intervals}).to_string();
            BoundaryIdentity::with_algebraic_conditions(&system,&[Atom::var(symbol!("pp_tth::physical_scalar_corner"))],
                &Atom::var(symbol!("pp_tth::dDk_over_i_pi_D_over_2")),Prescription::PlusI0,&domain,&[Atom::var(scale)])
        }).collect::<Result<Vec<_>>>()?;
        Ok(Self {
            directory: directory.join("verified-scalar-corners"),
            identities,
            source: CachedPoint::Exact(BTreeMap::from([(scale, Atom::one())])),
            range: EpsilonRange::new(-2, last)?,
            digits,
        })
    }

    pub fn restore(&self) -> Result<Vec<Option<LaurentExpansion>>> {
        let cache = RustFlowCache::load(&self.directory)?;
        let mut out = Vec::with_capacity(self.identities.len());
        for id in &self.identities {
            let record = cache
                .entries()
                .iter()
                .filter(|r| {
                    r.identity.key() == id.key()
                        && r.kind == PointKind::Physical
                        && matches!((&r.point,&self.source),(CachedPoint::Exact(a),CachedPoint::Exact(b)) if a==b)
                        && r.range.leading == self.range.leading
                        && r.range.last >= self.range.last
                        && r.accuracy.verified_digits() >= self.digits
                })
                .max_by_key(|r| r.accuracy.verified_digits());
            out.push(record.map(|r| {
                LaurentExpansion {
                    coefficients: (self.range.leading..=self.range.last)
                        .zip(&r.coefficients)
                        .map(|(k, row)| (k, row[0].clone()))
                        .collect(),
                    comparison_errors: (self.range.leading..=self.range.last)
                        .zip(r.accuracy.comparison_errors())
                        .map(|(k, row)| (k, row[0].clone()))
                        .collect(),
                    verified_digits: Some(r.accuracy.verified_digits()),
                    working_bits: r.accuracy.working_bits(),
                    samples: 0,
                    validation_samples: 0,
                    refinements: 0,
                }
            }));
        }
        Ok(out)
    }

    pub fn save_group(
        &self,
        columns: impl Iterator<Item = usize>,
        series: &[LaurentExpansion],
    ) -> Result<()> {
        let mut records = Vec::with_capacity(series.len());
        for (c, s) in columns.zip(series) {
            let values = (self.range.leading..=self.range.last)
                .map(|i| {
                    s.coefficients
                        .get(&i)
                        .cloned()
                        .map(|v| vec![v])
                        .ok_or_else(|| {
                            Error::IncompleteReduction("native scalar coefficient missing".into())
                        })
                })
                .collect::<Result<Vec<_>>>()?;
            let errors = (self.range.leading..=self.range.last)
                .map(|i| {
                    s.comparison_errors
                        .get(&i)
                        .cloned()
                        .map(|v| vec![v])
                        .ok_or_else(|| Error::Accuracy("native scalar error missing".into()))
                })
                .collect::<Result<Vec<_>>>()?;
            let digits = s
                .verified_digits
                .filter(|&d| d >= self.digits)
                .ok_or_else(|| {
                    Error::Accuracy(
                        "native scalar source did not verify its requested precision".into(),
                    )
                })?;
            let accuracy = BoundaryAccuracy::supplied(
                digits,
                s.working_bits,
                errors,
                "independent finite-regulator fits and precision refinement by RustFlow auxiliary-mass flow",
            )?;
            records.push(CachedBoundary {
                identity: self.identities[c].clone(),
                point: self.source.clone(),
                kind: PointKind::Physical,
                range: self.range,
                coefficients: values,
                accuracy,
            });
        }
        fs::create_dir_all(&self.directory)?;
        let writer = OpenOptions::new()
            .create(true)
            .truncate(false)
            .read(true)
            .write(true)
            .open(self.directory.join("writer.lock"))?;
        writer.lock()?;
        let mut cache = RustFlowCache::load(&self.directory)?;
        cache.insert_many(records)?;
        cache.save(&self.directory)
    }
}
