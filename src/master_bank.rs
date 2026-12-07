//! Channel-wide one-loop scalar basis in the measure d^Dk/(iπ^(D/2)).
//!
//! Routing equivalences use the complete labelled Feynman polynomial. At a
//! fixed set of invariants the same index-parametric IBP code works over the
//! Symbolica rational, prime and expression fields. All masses and invariants
//! are in units of the top mass squared; every propagator has the +i0 sign.

mod algebra;
mod boundary;
pub use boundary::{BankBoundary, BoundaryFamily, BoundaryMeasurement, BoundaryPlan};
mod connection;
mod generic;
mod moments;
mod physical;
pub use physical::{BankPoint, BankSource, DimensionalBank, PhysicalConnection, PreparedBank};
mod published;
pub use published::{LowerControls, PublishedBoundary};
mod reduction;
mod row_cache;
mod source_cache;
mod symmetries;
pub mod two_loop_transport;
#[cfg(test)]
mod tests;
pub use symmetries::CommonBank;

use crate::families::{Family, Inventory, Mass, Propagator, ScalarSector};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};
use symbolica::domains::Field;

use algebra::{inverse_and_kernel, linear};

pub type Expansion<T> = BTreeMap<usize, T>;

/// Position (in the new sector) → slot in the current sector.
#[derive(Clone)]
struct Pinch {
    sector: usize,
    slots: Vec<usize>,
}

struct Sector {
    key: ScalarSector,
    propagators: Vec<Propagator>,
    pinches: Vec<Pinch>,
}

/// Immutable map from routed families to labelled one-loop Feynman polynomials.
/// Ordering by sector size followed by the full polynomial keeps pinches first.
pub struct SectorCatalog {
    sectors: Vec<Sector>,
    index: BTreeMap<ScalarSector, usize>,
    generic_masters: std::sync::OnceLock<Vec<usize>>,
    relation_pivots: std::sync::OnceLock<Vec<usize>>,
}

impl SectorCatalog {
    pub fn new(inventory: &Inventory) -> Self {
        Self::from_families(inventory.originals())
    }

    pub fn from_families(families: impl IntoIterator<Item = Family>) -> Self {
        let families: BTreeSet<_> = families.into_iter().flat_map(|f| f.pinches()).collect();
        let mut representatives = BTreeMap::new();
        for family in families {
            let (key, permutation) = ScalarSector::with_slots(&family);
            representatives
                .entry((permutation.len(), key))
                .or_insert_with(|| {
                    permutation
                        .iter()
                        .map(|&i| family.propagators[i])
                        .collect::<Vec<_>>()
                });
        }
        let index: BTreeMap<_, _> = representatives
            .keys()
            .enumerate()
            .map(|(i, (_, key))| (key.clone(), i))
            .collect();
        let sectors = representatives
            .into_iter()
            .map(|((_, key), propagators)| {
                let pinches = (0..propagators.len())
                    .map(|dropped| {
                        let original: Vec<_> =
                            (0..propagators.len()).filter(|&i| i != dropped).collect();
                        let subfamily = Family {
                            propagators: original.iter().map(|&i| propagators[i]).collect(),
                        };
                        let (key, permutation) = ScalarSector::with_slots(&subfamily);
                        Pinch {
                            sector: index[&key],
                            slots: permutation.into_iter().map(|i| original[i]).collect(),
                        }
                    })
                    .collect();
                Sector {
                    key,
                    propagators,
                    pinches,
                }
            })
            .collect();
        Self {
            sectors,
            index,
            generic_masters: Default::default(),
            relation_pivots: Default::default(),
        }
    }

    pub fn len(&self) -> usize {
        self.sectors.len()
    }
    pub fn is_empty(&self) -> bool {
        self.sectors.is_empty()
    }

    /// Every labelled scalar sector, including pinches removed from the independent basis.
    pub fn sector_keys(&self) -> impl Iterator<Item = &ScalarSector> {
        self.sectors.iter().map(|sector| &sector.key)
    }
}

#[derive(Clone)]
enum Rule<T> {
    Scaleless,
    Master { column: usize },
    VanishingGram { row_sums: Vec<T> },
    CayleyNull { vector: Vec<T> },
    Translation { vector: Vec<T> },
}

#[derive(Clone)]
struct Geometry<T> {
    inverse: Option<Vec<Vec<T>>>,
    rule: Rule<T>,
}

#[derive(Debug, Default, Serialize)]
pub struct RankBySector {
    pub scaleless: BTreeMap<usize, usize>,
    pub vanishing_gram: BTreeMap<usize, usize>,
    pub cayley_null: BTreeMap<usize, usize>,
    pub translation: BTreeMap<usize, usize>,
    pub masters: BTreeMap<usize, usize>,
}

/// One independent evaluation of the full reduction map in a Symbolica field.
/// Fresh primes and kinematic samples must preserve the ordered master keys.
pub struct ScalarBank<'a, F: Field> {
    catalog: &'a SectorCatalog,
    field: F,
    invariants: [F::Element; 7],
    dimension: F::Element,
    geometry: Vec<Geometry<F::Element>>,
    masters: Vec<usize>,
    cache: BTreeMap<(u16, usize, Vec<u16>), Expansion<F::Element>>,
    shifted_corners: BTreeMap<(u16, usize), Expansion<F::Element>>,
}

impl<'a, F: Field> ScalarBank<'a, F> {
    pub fn new(
        catalog: &'a SectorCatalog,
        field: F,
        invariants: [F::Element; 7],
        dimension: F::Element,
    ) -> Result<Self, String> {
        if !field.is_one(&invariants[0]) {
            return Err("scalar bank requires invariants in units mt²=1".into());
        }
        let mut geometry = Vec::with_capacity(catalog.len());
        let mut masters = Vec::new();
        for (id, sector) in catalog.sectors.iter().enumerate() {
            let key = &sector.key;
            if key.is_scaleless() {
                geometry.push(Geometry {
                    inverse: None,
                    rule: Rule::Scaleless,
                });
                continue;
            }
            let n = key.masses.len();
            let mass = |m| match m {
                Mass::Zero => field.zero(),
                Mass::Top => field.one(),
                Mass::Higgs => invariants[1].clone(),
            };
            let mut y = vec![vec![field.zero(); n]; n];
            let mut pair = 0;
            for i in 0..n {
                for j in i..n {
                    let mut value = field.add(&mass(key.masses[i]), &mass(key.masses[j]));
                    if i != j {
                        field.sub_assign(
                            &mut value,
                            linear(&field, key.intervals[pair], &invariants),
                        );
                        pair += 1;
                    }
                    y[i][j] = value.clone();
                    y[j][i] = value;
                }
            }
            let (inverse, kernel) = inverse_and_kernel(&field, &y);
            let rule = if let Some(ref inv) = inverse {
                let row_sums: Vec<_> = inv.iter().map(|r| field.sum(r.iter().cloned())).collect();
                if field.is_zero(&field.sum(row_sums.iter().cloned())) {
                    Rule::VanishingGram { row_sums }
                } else {
                    let column = masters.len();
                    masters.push(id);
                    Rule::Master { column }
                }
            } else {
                let (_, vector) = kernel
                    .into_iter()
                    .map(|v| (v.iter().filter(|x| !field.is_zero(x)).count(), v))
                    .min_by_key(|(support, _)| *support)
                    .ok_or("singular Cayley matrix lacks a null vector")?;
                if field.is_zero(&field.sum(vector.iter().cloned())) {
                    Rule::Translation { vector }
                } else {
                    Rule::CayleyNull { vector }
                }
            };
            geometry.push(Geometry { inverse, rule });
        }
        Ok(Self {
            catalog,
            field,
            invariants,
            dimension,
            geometry,
            masters,
            cache: BTreeMap::new(),
            shifted_corners: BTreeMap::new(),
        })
    }

    /// A key's invariants keep their physical leg labels, even between channels.
    pub fn masters(&self) -> impl Iterator<Item = &ScalarSector> {
        self.masters.iter().map(|&i| &self.catalog.sectors[i].key)
    }

    pub fn ranks(&self) -> RankBySector {
        let mut counts = RankBySector::default();
        for (sector, geom) in self.catalog.sectors.iter().zip(&self.geometry) {
            let row = match geom.rule {
                Rule::Scaleless => &mut counts.scaleless,
                Rule::VanishingGram { .. } => &mut counts.vanishing_gram,
                Rule::CayleyNull { .. } => &mut counts.cayley_null,
                Rule::Translation { .. } => &mut counts.translation,
                Rule::Master { .. } => &mut counts.masters,
            };
            *row.entry(sector.key.masses.len()).or_default() += 1;
        }
        counts
    }

    /// Reduce a scalar integral, carrying all dots through each slot permutation.
    pub fn reduce(
        &mut self,
        family: &Family,
        powers: &[u16],
    ) -> Result<Expansion<F::Element>, String> {
        if powers.len() != family.propagators.len() {
            return Err("denominator powers have the wrong dimension".into());
        }
        let populated: Vec<_> = (0..powers.len()).filter(|&i| powers[i] != 0).collect();
        let subfamily = Family {
            propagators: populated.iter().map(|&i| family.propagators[i]).collect(),
        };
        let (key, order) = ScalarSector::with_slots(&subfamily);
        let id = *self
            .catalog
            .index
            .get(&key)
            .ok_or("unknown labelled scalar sector")?;
        self.reduce_id(
            0,
            id,
            order.into_iter().map(|i| powers[populated[i]]).collect(),
        )
    }
}
