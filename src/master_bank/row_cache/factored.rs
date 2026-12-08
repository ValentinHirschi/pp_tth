//! Exact multivariate Cayley algebra with Symbolica's factored denominator
//! field. Its results are converted back to the regular ordered bank field.
use super::{Poly, RatField, SparseRow, pentagon};
use crate::{
    families::Family,
    master_bank::{Expansion, ScalarBank, SectorCatalog},
};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};
use symbolica::{
    domains::{
        factorized_rational_polynomial::{
            FactorizedRationalPolynomial, FactorizedRationalPolynomialField,
        },
        integer::IntegerRing,
        rational_polynomial::FromNumeratorAndDenominator,
    },
    prelude::*,
};

type Coefficient = FactorizedRationalPolynomial<IntegerRing, u16>;
type FactoredField = FactorizedRationalPolynomialField<IntegerRing, u16>;
type FactoredBank<'a> = ScalarBank<'a, FactoredField>;

fn bank<'a>(
    original: &ScalarBank<'_, RatField>,
    catalog: &'a SectorCatalog,
) -> Result<FactoredBank<'a>, String> {
    let mut names = BTreeSet::new();
    for x in original.invariants.iter().chain([&original.dimension]) {
        for v in x
            .numerator
            .get_vars_ref()
            .iter()
            .chain(x.denominator.get_vars_ref())
        {
            if let PolyVariable::Symbol(sym) = v {
                names.insert(*sym);
            } else {
                return Err("unexpected nonsymbol in the rational physical chart".into());
            }
        }
    }
    let vars = Arc::new(
        names
            .into_iter()
            .map(PolyVariable::Symbol)
            .collect::<Vec<_>>(),
    );
    let convert = |v: &Poly| {
        v.to_expression()
            .to_factorized_rational_polynomial::<_, _, u16>(&Q, &Z, Some(vars.clone()))
    };
    ScalarBank::new(
        catalog,
        FactoredField::new(Z, vars.clone()),
        std::array::from_fn(|i| convert(&original.invariants[i])),
        convert(&original.dimension),
    )
}

fn unfactor(v: &Coefficient) -> Poly {
    let n = v.numerator.clone().mul_coeff(v.numer_coeff.clone());
    let mut d = n.constant(v.denom_coeff.clone());
    for (factor, power) in &v.denominators {
        d = &d * &factor.pow(*power);
    }
    Poly::from_num_den(n, d, &Z, false)
}

fn prepare_dotted(
    bank: &mut FactoredBank<'_>,
    column: usize,
    rows: &super::DottedRows<'_>,
) -> symbolica_amflow::Result<()> {
    let vars = bank.dimension.numerator.variables().clone();
    rows.prepare(bank, column, unfactor, |v| {
        v.to_expression()
            .to_factorized_rational_polynomial::<_, _, u16>(&Q, &Z, Some(vars.clone()))
    })
}

fn partials(
    f: &mut FactoredBank<'_>,
    column: usize,
    requested: [bool; 5],
    mut complete: impl FnMut(usize, &Expansion<Poly>) -> Result<(), String>,
) -> Result<SparseRow, String> {
    let mut result = std::array::from_fn(|_| Expansion::new());
    pentagon::partials(f, column, requested, |axis, data| {
        result[axis] = data.iter().map(|(&j, v)| (j, unfactor(v))).collect();
        complete(axis, &result[axis])
    })?;
    Ok(result)
}

/// Build only the Cayley geometry of the chosen pentagon and its pinches.
/// The stable sector labels map every local coefficient into the channel
/// columns before any complete derivative is checkpointed.
pub(super) fn compute(
    original: &ScalarBank<'_, RatField>,
    column: usize,
    columns: &BTreeMap<crate::families::ScalarSector, usize>,
    dotted: Option<&super::DottedRows<'_>>,
    requested: [bool; 5],
    mut complete: impl FnMut(usize, &Expansion<Poly>) -> Result<(), String>,
) -> Result<SparseRow, String> {
    let parent = &original.catalog.sectors[original.masters[column]];
    let catalog = SectorCatalog::from_families([Family {
        propagators: parent.propagators.clone(),
    }]);
    let mut compact = bank(original, &catalog)?;
    let keys = compact.masters().cloned().collect::<Vec<_>>();
    let local = keys
        .iter()
        .position(|k| k == &parent.key)
        .ok_or("the target pentagon is missing from its own local basis")?;
    let channel = keys
        .iter()
        .map(|k| {
            columns.get(k).copied().ok_or(
                "the factored Cayley field introduced a scalar outside the fixed channel basis",
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    if let Some(rows) = dotted {
        let local_columns = keys
            .iter()
            .cloned()
            .enumerate()
            .map(|(i, k)| (k, i))
            .collect();
        let subset = super::DottedRows {
            directory: rows.directory,
            identity: rows.identity,
            keys: &keys,
            columns: &local_columns,
        };
        prepare_dotted(&mut compact, local, &subset).map_err(|e| e.to_string())?;
    }
    let mut global = std::array::from_fn(|_| Expansion::new());
    partials(&mut compact, local, requested, |axis, data| {
        global[axis] = data.iter().map(|(&j, v)| (channel[j], v.clone())).collect();
        complete(axis, &global[axis])
    })?;
    Ok(global)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::families::{Family, Mass, Propagator};
    use crate::master_bank::SectorCatalog;

    #[test]
    fn factored_and_expanded_pentagon_rows_agree_as_rational_functions() {
        let props = [
            (Mass::Zero, [0; 4]),
            (Mass::Top, [0, 0, 1, 0]),
            (Mass::Top, [-1, 0, 1, 0]),
            (Mass::Top, [0, 1, 0, -1]),
            (Mass::Top, [0, 0, 0, -1]),
        ]
        .map(|(mass, shift)| Propagator { mass, shift });
        let catalog = SectorCatalog::from_families([Family {
            propagators: props.into(),
        }]);
        let z = Atom::var(symbol!("pp_tth::factored_test_x"));
        let e = Atom::var(symbol!("pp_tth::factored_test_e"));
        let poly = |a: Atom| a.to_rational_polynomial::<_, _, u16>(&Q, &Z, None);
        let inv = [
            Atom::one(),
            Atom::num(Rational::from((12, 23))),
            Atom::num(31) + z,
            Atom::num(-4),
            Atom::num(-7),
            Atom::num(-2),
            Atom::num(-6),
        ]
        .map(poly);
        let mut ordinary =
            ScalarBank::new(&catalog, RatField::new(Z), inv, poly(Atom::num(4) - e * 2)).unwrap();
        let i = ordinary
            .masters()
            .position(|k| k.masses.len() == 5)
            .unwrap();
        let left = ordinary.connection_row(i).unwrap();
        let keys = ordinary.masters().cloned().collect::<Vec<_>>();
        let columns = keys
            .iter()
            .cloned()
            .enumerate()
            .map(|(i, k)| (k, i))
            .collect();
        let directory = std::env::temp_dir().join(format!(
            "pp-tth-pentagon-dots-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        let stored = super::super::DottedRows {
            directory: &directory,
            identity: "test-dotted-cayley",
            keys: &keys,
            columns: &columns,
        };
        stored
            .prepare(&mut ordinary, i, Clone::clone, |v| v)
            .unwrap();
        assert_eq!(
            std::fs::read_dir(directory.join("dotted-pinches"))
                .unwrap()
                .count(),
            20
        );
        let right = compute(&ordinary, i, &columns, Some(&stored), [true; 5], |_, _| {
            Ok(())
        })
        .unwrap();
        for (a, b) in left.iter().zip(&right) {
            assert!(a.keys().eq(b.keys()));
            for (j, v) in a {
                assert!((v - &b[j]).numerator.is_zero());
            }
        }
    }
}
