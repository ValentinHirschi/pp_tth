//! Compose the five partials with the Cayley IBP before expanding a single
//! dotted lower sector. This is the same projective derivative as
//! ScalarBank::connection_row, specialized to a unit corner.
use super::super::{Expansion, ScalarBank, algebra::add_scaled};
use symbolica::domains::Field;

pub(in crate::master_bank) fn row<F: Field>(
    bank: &mut ScalarBank<'_, F>,
    column: usize,
) -> Result<[Expansion<F::Element>; 5], String> {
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
        let mut direct = f.zero();
        let mut s = vec![f.zero(); n];
        let mut projected = vec![vec![f.zero(); n]; n];
        for (i, r) in pairs.iter().enumerate() {
            for (j, interval) in r {
                let weight = interval[axis + 2];
                if weight == 0 {
                    continue;
                }
                let weight = f.nth(weight.into());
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
    }
    Ok(result)
}
