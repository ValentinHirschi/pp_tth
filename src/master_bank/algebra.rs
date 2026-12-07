use crate::families::Interval;
use std::collections::BTreeMap;
use symbolica::domains::Field;

pub(super) fn linear<F: Field>(field: &F, interval: Interval, x: &[F::Element; 7]) -> F::Element {
    field.sum(
        interval
            .into_iter()
            .zip(x)
            .filter_map(|(n, value)| (n != 0).then(|| field.mul(&field.nth(n.into()), value))),
    )
}

pub(super) fn add_scaled<F: Field>(
    field: &F,
    result: &mut BTreeMap<usize, F::Element>,
    row: &BTreeMap<usize, F::Element>,
    weight: &F::Element,
) {
    if field.is_zero(weight) {
        return;
    }
    for (&column, value) in row {
        let target = result.entry(column).or_insert_with(|| field.zero());
        field.add_mul_assign(target, weight, value);
    }
}

pub(super) fn eliminate<F: Field>(
    field: &F,
    block: &mut [Vec<F::Element>],
    columns: usize,
) -> Vec<usize> {
    let mut pivots = Vec::new();
    for col in 0..columns {
        let first = pivots.len();
        let Some(pivot) = (first..block.len()).find(|&i| !field.is_zero(&block[i][col])) else {
            continue;
        };
        block.swap(pivot, first);
        let scale = field.inv(&block[first][col]);
        for x in &mut block[first] {
            field.mul_assign(x, &scale);
        }
        let normalized = block[first].clone();
        for (r, row) in block.iter_mut().enumerate() {
            if r == first || field.is_zero(&row[col]) {
                continue;
            }
            let scale = field.neg(&row[col]);
            for (out, v) in row.iter_mut().zip(&normalized).skip(col) {
                field.add_mul_assign(out, &scale, v);
            }
        }
        pivots.push(col);
    }
    pivots
}

pub(super) fn inverse_and_kernel<F: Field>(
    field: &F,
    matrix: &[Vec<F::Element>],
) -> (Option<Vec<Vec<F::Element>>>, Vec<Vec<F::Element>>) {
    let n = matrix.len();
    let mut extended = matrix.to_vec();
    for (i, row) in extended.iter_mut().enumerate() {
        row.extend((0..n).map(|j| if i == j { field.one() } else { field.zero() }));
    }
    let pivots = eliminate(field, &mut extended, n);
    if pivots.len() == n {
        return (
            Some(extended.into_iter().map(|mut r| r.split_off(n)).collect()),
            Vec::new(),
        );
    }
    let nulls = (0..n)
        .filter(|j| !pivots.contains(j))
        .map(|j| {
            let mut v = vec![field.zero(); n];
            v[j] = field.one();
            for (r, &c) in pivots.iter().enumerate() {
                v[c] = field.neg(&extended[r][j]);
            }
            v
        })
        .collect();
    (None, nulls)
}
