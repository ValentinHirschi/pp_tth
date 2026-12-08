//! An external label exchange acts on the family, variables and derivative
//! directions together. In a chart of absolute Mandelstam variables this
//! recovers exact differential equations for every member of a crossing orbit.
use super::{Poly, RatField, SparseRow};
use crate::{
    families::{Family, ScalarSector},
    master_bank::ScalarBank,
};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use symbolica::prelude::*;

#[derive(Serialize, Deserialize)]
pub(super) struct Witness {
    source_sector: ScalarSector,
    exchange_beams: bool,
    exchange_top_pair: bool,
    derivative_permutation: [usize; 5],
}

pub(super) struct Crossing {
    beams: bool,
    top: bool,
    axes: [usize; 5],
    columns: Vec<usize>,
    swaps: Vec<(PolyVariable, PolyVariable)>,
}

pub(super) struct ChartCrossings(Vec<Crossing>);

impl ChartCrossings {
    pub(super) fn new(
        bank: &ScalarBank<'_, RatField>,
        columns: &BTreeMap<ScalarSector, usize>,
    ) -> Option<Self> {
        if bank.invariants[..2]
            .iter()
            .any(|v| !v.numerator.is_constant() || !v.denominator.is_constant())
        {
            return None;
        }
        let variables = bank.invariants[2..]
            .iter()
            .map(|v| match v.to_expression().as_view() {
                AtomView::Var(var) => Some(PolyVariable::Symbol(var.get_symbol())),
                _ => None,
            })
            .collect::<Option<Vec<_>>>()?;
        // A substitution into a restricted ray could also move a fixed mass
        // or epsilon. Only independent, absolute coordinate charts qualify.
        if variables.iter().collect::<BTreeSet<_>>().len() != 5
            || bank
                .dimension
                .numerator
                .get_vars_ref()
                .iter()
                .chain(bank.dimension.denominator.get_vars_ref())
                .any(|v| variables.contains(v))
        {
            return None;
        }
        Some(Self::from_variables(bank, columns, variables))
    }

    fn from_variables<F: symbolica::domains::Field>(
        bank: &ScalarBank<'_, F>,
        columns: &BTreeMap<ScalarSector, usize>,
        variables: Vec<PolyVariable>,
    ) -> Self {
        let mut maps = Vec::new();
        for (beams, top) in [(true, false), (false, true), (true, true)] {
            let mut axes = [0, 1, 2, 3, 4];
            if beams {
                axes.swap(1, 3);
                axes.swap(2, 4);
            }
            if top {
                axes.swap(1, 2);
                axes.swap(3, 4);
            }
            let partners = bank
                .masters
                .iter()
                .map(|&id| {
                    let mut propagators = bank.catalog.sectors[id].propagators.clone();
                    for p in &mut propagators {
                        if beams {
                            p.shift.swap(0, 1);
                        }
                        if top {
                            p.shift.swap(2, 3);
                        }
                    }
                    columns
                        .get(&ScalarSector::from_family(&Family { propagators }))
                        .copied()
                })
                .collect::<Option<Vec<_>>>();
            // A partial catalogue may contain only one member of a crossing.
            if let Some(columns) = partners {
                let swaps = axes
                    .iter()
                    .enumerate()
                    .filter(|(i, j)| *i < **j)
                    .map(|(i, &j)| (variables[i].clone(), variables[j].clone()))
                    .collect();
                maps.push(Crossing {
                    beams,
                    top,
                    axes,
                    columns,
                    swaps,
                });
            }
        }
        Self(maps)
    }

    pub(super) fn available(
        &self,
        target: usize,
        available: impl Fn(usize) -> bool,
    ) -> Option<(&Crossing, usize)> {
        self.0.iter().find_map(|map| {
            let source = map.columns[target];
            (source != target && available(source)).then_some((map, source))
        })
    }
}

impl Crossing {
    pub(super) fn witness(&self, source: &ScalarSector) -> Witness {
        Witness {
            source_sector: source.clone(),
            exchange_beams: self.beams,
            exchange_top_pair: self.top,
            derivative_permutation: self.axes,
        }
    }

    fn coefficient(&self, mut value: Poly) -> Poly {
        let scratch = PolyVariable::Symbol(symbol!("pp_tth::bank_crossing_swap"));
        for poly in [&mut value.numerator, &mut value.denominator] {
            for (a, b) in &self.swaps {
                poly.rename_variable(a, &scratch);
                poly.rename_variable(b, a);
                poly.rename_variable(&scratch, b);
            }
        }
        value
    }

    pub(super) fn transform(&self, source: &SparseRow) -> SparseRow {
        // Each beam/top permutation is its own inverse, including their product.
        std::array::from_fn(|a| {
            source[self.axes[a]]
                .iter()
                .map(|(&j, c)| (self.columns[j], self.coefficient(c.clone())))
                .collect()
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        families::{Inventory, Mass, Propagator},
        master_bank::{PublishedBoundary, SectorCatalog},
    };
    use std::path::Path;

    fn parameters() -> [Symbol; 5] {
        [
            symbol!("pp_tth::bank_z1"),
            symbol!("pp_tth::bank_z2"),
            symbol!("pp_tth::bank_z3"),
            symbol!("pp_tth::bank_z4"),
            symbol!("pp_tth::bank_z5"),
        ]
    }

    /// Both reduced integer polynomial pairs are coprime. Compare them
    /// exactly up to their overall scalar unit after unifying variable order.
    fn exact_row(left: SparseRow, right: SparseRow) -> usize {
        let mut entries = 0;
        for (left, right) in left.into_iter().zip(right) {
            assert!(left.keys().eq(right.keys()));
            for ((_, mut a), (_, mut b)) in left.into_iter().zip(right) {
                a.unify_variables(&mut b);
                let oa = a.denominator.lcoeff();
                let ob = b.denominator.lcoeff();
                assert!(
                    a.numerator.mul_coeff(ob.clone()) == b.numerator.mul_coeff(oa.clone()),
                    "different crossed numerators"
                );
                assert!(
                    a.denominator.mul_coeff(ob) == b.denominator.mul_coeff(oa),
                    "different crossed denominators"
                );
                entries += 1;
            }
        }
        entries
    }

    #[test]
    fn labelled_crossings_match_independent_multivariate_triangle_reductions() {
        // Three lines of the routed D099 pentagon, plus both physical label exchanges.
        let mut families = Vec::new();
        for beams in [false, true] {
            for top in [false, true] {
                let propagators = [
                    (Mass::Zero, [0; 4]),
                    (Mass::Top, [-1, 0, 1, 0]),
                    (Mass::Top, [0, 1, 0, -1]),
                ]
                .into_iter()
                .map(|(mass, mut shift)| {
                    if beams {
                        shift.swap(0, 1);
                    }
                    if top {
                        shift.swap(2, 3);
                    }
                    Propagator { mass, shift }
                })
                .collect();
                families.push(Family { propagators });
            }
        }
        let catalog = SectorCatalog::from_families(families);
        let poly = |a: Atom| a.to_rational_polynomial::<_, _, u16>(&Q, &Z, None);
        let axes = parameters();
        let x = std::array::from_fn(|i| match i {
            0 => poly(Atom::one()),
            1 => poly(Atom::num(Rational::from((1, 2)))),
            i => poly(Atom::var(axes[i - 2])),
        });
        let mut bank = ScalarBank::new(
            &catalog,
            RatField::new(Z),
            x,
            poly(Atom::num(4) - Atom::var(symbol!("pp_tth::bank_epsilon")) * 2),
        )
        .unwrap();
        let columns = bank
            .masters()
            .cloned()
            .enumerate()
            .map(|(i, k)| (k, i))
            .collect();
        let group = ChartCrossings::new(&bank, &columns).unwrap();
        assert_eq!(group.0.len(), 3);
        let first = bank
            .masters()
            .position(|key| key.masses.len() == 3)
            .unwrap();
        let source = bank.connection_row(first).unwrap();
        let mut different = false;
        for map in group.0 {
            let matched = map.columns[first];
            different |= matched != first;
            let target = bank.connection_row(matched).unwrap();
            assert!(exact_row(map.transform(&source), target) > 0);
        }
        assert!(different);
    }

    #[test]
    #[ignore = "requires independently reduced five-variable gg checkpoint files"]
    fn independent_full_pentagon_checkpoints_are_exact_crossings() {
        let directory = std::env::var("PP_TTH_VERIFY_FIVE_COORDINATE_ROWS")
            .expect("supply a complete physical-de/<identity> row directory");
        let dir = Path::new(&directory);
        let identity = dir.file_name().unwrap().to_str().unwrap();
        let json: serde_json::Value =
            serde_json::from_str(include_str!("../../../benchmarks/one-loop-families.json"))
                .unwrap();
        let inventory: Inventory =
            serde_json::from_value(json["channels"]["gg"]["inventory"].clone()).unwrap();
        let catalog = SectorCatalog::new(&inventory);
        let point = PublishedBoundary::point();
        let inv = std::array::from_fn(|i| match i {
            0 => Rational::from(1),
            1 => point.higgs_mass_squared.clone(),
            i => point.coordinates[i - 2].clone(),
        });
        let bank = ScalarBank::new(&catalog, Q, inv, Rational::from((17, 5))).unwrap();
        let keys = bank.masters().cloned().collect::<Vec<_>>();
        let columns = keys
            .iter()
            .cloned()
            .enumerate()
            .map(|(i, k)| (k, i))
            .collect();
        let maps = ChartCrossings::from_variables(
            &bank,
            &columns,
            parameters().map(PolyVariable::Symbol).into(),
        );
        let paths = keys
            .iter()
            .map(|k| {
                dir.join(format!(
                    "row-{}.json",
                    blake3::hash(&serde_json::to_vec(k).unwrap()).to_hex()
                ))
            })
            .collect::<Vec<_>>();
        let mut pairs = Vec::new();
        for (m, map) in maps.0.iter().enumerate() {
            for (i, _) in keys.iter().enumerate().filter(|(_, k)| k.masses.len() == 5) {
                let j = map.columns[i];
                if i >= j || !paths[j].is_file() || !paths[i].is_file() {
                    continue;
                }
                pairs.push((std::fs::metadata(&paths[i]).unwrap().len(), m, i, j));
            }
        }
        pairs.sort_by_key(|v| std::cmp::Reverse(v.0));
        for (_, m, i, j) in pairs {
            // A previously generated copy cannot serve as a second reduction.
            let original = |n: usize| {
                #[derive(Deserialize)]
                struct Origin {
                    crossing: Option<Witness>,
                }
                let file = std::io::BufReader::new(std::fs::File::open(&paths[n]).unwrap());
                serde_json::from_reader::<_, Origin>(file)
                    .unwrap()
                    .crossing
                    .is_none()
            };
            if !original(i) || !original(j) {
                continue;
            }
            let read = |n: usize| {
                super::super::read_row(&paths[n], identity, &keys[n], &columns)
                    .unwrap()
                    .unwrap()
                    .0
            };
            let map = &maps.0[m];
            let start = std::time::Instant::now();
            let entries = exact_row(map.transform(&read(i)), read(j));
            println!(
                "{}",
                serde_json::json!({"source_column":i,"destination_column":j,"source_key":keys[i],"destination_key":keys[j],"exchange_beams":map.beams,"exchange_top_pair":map.top,"axes":map.axes,"checked_nonzero_multivariate_coefficients":entries,"seconds":start.elapsed().as_secs_f64()})
            );
            return;
        }
        panic!("no independent complete crossing-related five-line rows in {directory}");
    }
}
