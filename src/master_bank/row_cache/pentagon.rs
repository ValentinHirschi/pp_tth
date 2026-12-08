//! Compose the five partials with the Cayley IBP before expanding a single
//! dotted lower sector. This is the same projective derivative as
//! ScalarBank::connection_row, specialized to a unit corner.
use super::super::{Expansion, ScalarBank, algebra::add_scaled};
use symbolica::domains::Field;

#[cfg(test)]
pub(in crate::master_bank) fn row<F: Field>(
    bank: &mut ScalarBank<'_, F>,
    column: usize,
) -> Result<[Expansion<F::Element>; 5], String> {
    partials(bank, column, [true; 5], |_, _| Ok(()))
}

pub(super) fn partials<F: Field>(
    bank: &mut ScalarBank<'_, F>,
    column: usize,
    requested: [bool; 5],
    complete: impl FnMut(usize, &Expansion<F::Element>) -> Result<(), String>,
) -> Result<[Expansion<F::Element>; 5], String> {
    weighted_partials(
        bank,
        column,
        requested,
        |f, axis, interval| match interval[axis + 2] {
            0 => f.zero(),
            coefficient => f.nth(coefficient.into()),
        },
        complete,
    )
}

/// Pull the same Cayley identities back directly along a direction including
/// both the Higgs mass and the five external invariants. This is valid for
/// every non-scaleless unit corner in the local scalar basis.
pub(in crate::master_bank) fn directional<F: Field>(
    bank: &mut ScalarBank<'_, F>,
    column: usize,
    direction: &[F::Element; 7],
) -> Result<Expansion<F::Element>, String> {
    let [row] = weighted_partials(
        bank,
        column,
        [true],
        |f, _, interval| {
            f.sum(
                interval
                    .iter()
                    .zip(direction)
                    .filter(|(w, _)| **w != 0)
                    .map(|(&w, v)| f.mul(&f.nth(w.into()), v)),
            )
        },
        |_, _| Ok(()),
    )?;
    Ok(row)
}

fn weighted_partials<F: Field, const N: usize>(
    bank: &mut ScalarBank<'_, F>,
    column: usize,
    requested: [bool; N],
    weight: impl Fn(&F, usize, &crate::families::Interval) -> F::Element,
    mut complete: impl FnMut(usize, &Expansion<F::Element>) -> Result<(), String>,
) -> Result<[Expansion<F::Element>; N], String> {
    let id = bank.masters[column];
    let key = &bank.catalog.sectors[id].key;
    let n = key.masses.len();
    let inv = bank.geometry[id]
        .inverse
        .as_ref()
        .ok_or("singular modified Cayley matrix")?
        .clone();
    let f = bank.field.clone();
    let b = inv
        .iter()
        .map(|r| f.sum(r.iter().cloned()))
        .collect::<Vec<_>>();
    let big_b = f.sum(b.iter().cloned());
    let normal = b.iter().map(|v| f.div(v, &big_b)).collect::<Vec<_>>();
    let mut pairs = vec![Vec::new(); n];
    let mut pos = 0;
    for (i, r) in pairs.iter_mut().enumerate() {
        for j in i + 1..n {
            r.push((j, key.intervals[pos]));
            pos += 1;
        }
    }
    // Differentiate interval (i,j), using I(a+ei) from the i-th
    // Cayley inverse row. L(l,k)=I(a−el+ek), l!=k, is a dotted pinch.
    // With S_i=sum_{j>i} d_ij b_j/B its coefficient is
    // (Y^-1 S)_l + sum_{j>k} d_kj (Y^-1)_jl − b_l S_k.
    let mut pinches = Vec::new();
    for l in 0..n {
        for k in 0..n {
            if l != k {
                let mut powers = vec![1; n];
                powers[l] = 0;
                powers[k] = 2;
                let expansion = bank.reduce_id(0, id, powers)?;
                if !expansion.is_empty() {
                    pinches.push((l, k, expansion));
                }
            }
        }
    }
    let d_minus_n = f.sub(&bank.dimension, &f.nth((n as i64).into()));
    let mut result = std::array::from_fn(|_| Expansion::new());
    for (axis, row) in result.iter_mut().enumerate() {
        if !requested[axis] {
            continue;
        }
        let mut direct = f.zero();
        let mut s = vec![f.zero(); n];
        let mut projected = vec![vec![f.zero(); n]; n];
        for (i, r) in pairs.iter().enumerate() {
            for (j, interval) in r {
                let weight = weight(&f, axis, interval);
                if f.is_zero(&weight) {
                    continue;
                }
                f.add_mul_assign(&mut direct, &weight, &inv[i][*j]);
                f.add_mul_assign(&mut s[i], &weight, &normal[*j]);
                for (l, entry) in projected[i].iter_mut().enumerate() {
                    f.add_mul_assign(entry, &weight, &inv[*j][l]);
                }
            }
        }
        let dot = f.sum(s.iter().zip(&b).map(|(u, v)| f.mul(u, v)));
        f.sub_mul_assign(&mut direct, &d_minus_n, &dot);
        row.insert(column, direct);
        let back = (0..n)
            .map(|l| {
                f.sum(
                    s.iter()
                        .enumerate()
                        .filter(|(_, v)| !f.is_zero(v))
                        .map(|(i, u)| f.mul(u, &inv[i][l])),
                )
            })
            .collect::<Vec<_>>();
        for (l, k, lower) in &pinches {
            let mut factor = f.add(&back[*l], &projected[*k][*l]);
            f.sub_mul_assign(&mut factor, &b[*l], &s[*k]);
            add_scaled(&f, row, lower, &factor);
        }
        row.retain(|_, v| !f.is_zero(v));
        complete(axis, row)?;
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use crate::{
        families::{Family, Mass, Propagator},
        master_bank::{CommonBank, SectorCatalog},
    };
    use symbolica::prelude::*;

    #[test]
    fn higgs_coordinate_derivative_matches_the_integrated_massive_bubble() {
        let prop = |shift| Propagator {
            mass: Mass::Top,
            shift,
        };
        let catalog = SectorCatalog::from_families([Family {
            propagators: vec![prop([0; 4]), prop([1, 1, -1, -1])],
        }]);
        let x = [1, 1, 17, -2, -4, -3, -5].map(Rational::from);
        let mut bank = CommonBank::new(&catalog, Q, x, Rational::from(3)).unwrap();
        let indices = bank.masters().map(|k| k.masses.len()).collect::<Vec<_>>();
        assert_eq!(indices, vec![1, 2]);
        let dh = [0, 1, 0, 0, 0, 0, 0].map(Rational::from);
        let derivative = bank.connection_in_direction(&dh).unwrap();
        let pi = std::f64::consts::PI.sqrt();
        // For d=3 the unit bubble is 2 sqrt(pi/h) atanh(sqrt(h)/2).
        let values = [2. * pi, 2. * pi * 0.5f64.atanh()];
        let result = derivative[1]
            .iter()
            .map(|(&j, v)| v.to_f64() * values[j])
            .sum::<f64>();
        assert!((result - pi * (2. / 3. - 0.5f64.atanh())).abs() < 2e-15);
        assert!(derivative[0].is_empty());
    }
}
