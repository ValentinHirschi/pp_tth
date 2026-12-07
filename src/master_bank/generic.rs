//! Freeze the physical basis using the labelled Cayley and external Gram
//! determinants. A nonzero finite-field evaluation proves a determinant is
//! nonzero over Q(x). Every zero at that probe receives a symbolic check.
use super::algebra::{eliminate, linear};
use crate::families::{Interval, Mass, ScalarSector};
use symbolica::{
    domains::{
        Ring,
        finite_field::{FiniteFieldCore, Zp64},
        integer::IntegerRing,
    },
    prelude::*,
};

fn rational_chart() -> [RationalPolynomial<IntegerRing, u16>; 7] {
    [
        Atom::one(),
        Atom::var(symbol!("pp_tth::generic_h")),
        Atom::var(symbol!("pp_tth::generic_s")),
        Atom::var(symbol!("pp_tth::generic_t13")),
        Atom::var(symbol!("pp_tth::generic_t14")),
        Atom::var(symbol!("pp_tth::generic_t23")),
        Atom::var(symbol!("pp_tth::generic_t24")),
    ]
    .map(|a| a.to_rational_polynomial(&Q, &Z, None))
}

fn determinant<F: Ring>(f: &F, a: &[Vec<F::Element>], row: usize, columns: usize) -> F::Element {
    if columns == 0 {
        return f.one();
    }
    let mut terms = f.zero();
    let mut active = columns;
    let mut positive = true;
    while active != 0 {
        let col = active.trailing_zeros() as usize;
        let bit = 1usize << col;
        if !f.is_zero(&a[row][col]) {
            let minor = determinant(f, a, row + 1, columns ^ bit);
            if positive {
                f.add_mul_assign(&mut terms, &a[row][col], &minor);
            } else {
                f.sub_mul_assign(&mut terms, &a[row][col], &minor);
            }
        }
        active ^= bit;
        positive = !positive;
    }
    terms
}

fn full_rank(a: &[Vec<Interval>]) -> bool {
    let m = (1usize << a.len()) - 1;
    let field = Zp64::new(65537);
    let witness = [1, 379, 103, 199, 307, 401, 503].map(|v| field.to_element(v));
    let numeric = a
        .iter()
        .map(|row| row.iter().map(|&c| linear(&field, c, &witness)).collect())
        .collect::<Vec<_>>();
    if !field.is_zero(&determinant(&field, &numeric, 0, m)) {
        return true;
    }
    let field = RationalPolynomialField::new(Z);
    let x = rational_chart();
    let symbolic = a
        .iter()
        .map(|row| row.iter().map(|&c| linear(&field, c, &x)).collect())
        .collect::<Vec<_>>();
    !field.is_zero(&determinant(&field, &symbolic, 0, m))
}

pub(super) fn is_generic_master(key: &ScalarSector) -> bool {
    let n = key.masses.len();
    if n == 0 || key.is_scaleless() {
        return false;
    }
    let ms = key
        .masses
        .iter()
        .map(|m| match m {
            Mass::Zero => [0; 7],
            Mass::Top => [1, 0, 0, 0, 0, 0, 0],
            Mass::Higgs => [0, 1, 0, 0, 0, 0, 0],
        })
        .collect::<Vec<_>>();
    let mut distances = vec![vec![[0; 7]; n]; n];
    let mut k = 0;
    for i in 0..n {
        for j in i + 1..n {
            distances[i][j] = key.intervals[k];
            distances[j][i] = key.intervals[k];
            k += 1;
        }
    }
    let cayley = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| std::array::from_fn(|k| ms[i][k] + ms[j][k] - distances[i][j][k]))
                .collect()
        })
        .collect::<Vec<_>>();
    if !full_rank(&cayley) {
        return false;
    }
    // Twice the Gram of independent chords r_i−r_0. Its determinant vanishes
    // exactly when 1^T Y^-1 1 does, provided the Cayley matrix is invertible.
    let gram = (1..n)
        .map(|i| {
            (1..n)
                .map(|j| {
                    std::array::from_fn(|k| {
                        distances[0][i][k] + distances[0][j][k] - distances[i][j][k]
                    })
                })
                .collect()
        })
        .collect::<Vec<_>>();
    full_rank(&gram)
}

pub(super) fn relation_pivots(n: usize, rows: &[Vec<(usize, Interval)>]) -> Vec<usize> {
    let f = RationalPolynomialField::new(Z);
    let x = rational_chart();
    let mut matrix = rows
        .iter()
        .map(|row| {
            let mut out = vec![f.zero(); n];
            for &(c, coefficient) in row {
                f.add_assign(&mut out[c], linear(&f, coefficient, &x));
            }
            out
        })
        .collect::<Vec<_>>();
    eliminate(&f, &mut matrix, n)
}
