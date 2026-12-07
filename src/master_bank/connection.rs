//! Physical derivatives act on the exact Feynman polynomial. For distinct
//! propagators, ∂I/∂(ri−rj)² = I^(D+2)(1+ei+ej) at unit powers.
//! The projective identity Σ a_j I^(D+2)(a+ej) = −I^D(a) eliminates
//! the dimension shift explicitly. Set b=Y⁻¹1, B=1ᵀb. The coefficient
//! of I^D(a−ek) is Y⁻¹_jk−b_j b_k/B; that of I^D(a) is −b_j/B.

use super::algebra::add_scaled;
use super::{Expansion, ScalarBank};
use symbolica::domains::Field;

impl<F: Field> ScalarBank<'_, F> {
    /// Five sparse matrices ordered s12,t13,t14,t23,t24. Each matrix contains
    /// one row per master. The quark and Higgs masses remain fixed.
    pub fn connection(&mut self) -> Result<[Vec<Expansion<F::Element>>; 5], String> {
        let mut all: [Vec<Expansion<F::Element>>; 5] =
            std::array::from_fn(|_| Vec::with_capacity(self.masters.len()));
        for column in 0..self.masters.len() {
            let id = self.masters[column];
            let n = self.catalog.sectors[id].key.masses.len();
            let inv = self.geometry[id]
                .inverse
                .as_ref()
                .ok_or("singular physical master")?
                .clone();
            let b: Vec<_> = inv
                .iter()
                .map(|r| self.field.sum(r.iter().cloned()))
                .collect();
            let big_b = self.field.sum(b.iter().cloned());
            let mut derivative: [Expansion<F::Element>; 5] =
                std::array::from_fn(|_| Expansion::new());
            let mut pair = 0;
            for i in 0..n {
                let mut a = vec![1; n];
                a[i] += 1;
                for j in (i + 1)..n {
                    let interval = self.catalog.sectors[id].key.intervals[pair];
                    pair += 1;
                    if interval[2..].iter().all(|&n| n == 0) {
                        continue;
                    }
                    let base = self.reduce_id(0, id, a.clone())?;
                    let bj = self.field.div(&b[j], &big_b);
                    let mut row = Expansion::new();
                    add_scaled(&self.field, &mut row, &base, &self.field.neg(&bj));
                    for k in 0..n {
                        let weight = self.field.sub(&inv[j][k], &self.field.mul(&bj, &b[k]));
                        if self.field.is_zero(&weight) {
                            continue;
                        }
                        let mut lowered = a.clone();
                        lowered[k] -= 1;
                        let rhs = self.reduce_id(0, id, lowered)?;
                        add_scaled(&self.field, &mut row, &rhs, &weight);
                    }
                    for (axis, &n) in interval[2..].iter().enumerate() {
                        if n != 0 {
                            add_scaled(
                                &self.field,
                                &mut derivative[axis],
                                &row,
                                &self.field.nth(n.into()),
                            );
                        }
                    }
                }
            }
            for (axis, mut row) in derivative.into_iter().enumerate() {
                row.retain(|_, v| !self.field.is_zero(v));
                all[axis].push(row);
            }
        }
        Ok(all)
    }
}
