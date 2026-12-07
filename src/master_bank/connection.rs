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
            for (axis, row) in self.connection_row(column)?.into_iter().enumerate() {
                all[axis].push(row);
            }
        }
        Ok(all)
    }

    pub(super) fn connection_row(
        &mut self,
        column: usize,
    ) -> Result<[Expansion<F::Element>; 5], String> {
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
        // This symmetric projective matrix depends only on the sector. A
        // multivariate polynomial GCD can be expensive, so form it once.
        let normalized_b = b
            .iter()
            .map(|v| self.field.div(v, &big_b))
            .collect::<Vec<_>>();
        let projective = (0..n)
            .map(|j| {
                (0..n)
                    .map(|k| {
                        self.field
                            .sub(&inv[j][k], &self.field.mul(&normalized_b[j], &b[k]))
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let mut derivative: [Expansion<F::Element>; 5] = std::array::from_fn(|_| Expansion::new());
        let mut pair = 0;
        for i in 0..n {
            let mut pairs = Vec::new();
            for j in i + 1..n {
                let interval = self.catalog.sectors[id].key.intervals[pair];
                pair += 1;
                if interval[2..].iter().any(|&w| w != 0) {
                    pairs.push((j, interval));
                }
            }
            if pairs.is_empty() {
                continue;
            }
            let mut raised = vec![1; n];
            raised[i] += 1;
            let base = self.reduce_id(0, id, raised.clone())?;
            let mut lowers = Vec::new();
            for k in 0..n {
                if pairs
                    .iter()
                    .all(|&(j, _)| self.field.is_zero(&projective[j][k]))
                {
                    continue;
                }
                let mut powers = raised.clone();
                powers[k] -= 1;
                lowers.push((k, self.reduce_id(0, id, powers)?));
            }
            for (j, interval) in pairs {
                let mut row = Expansion::new();
                add_scaled(
                    &self.field,
                    &mut row,
                    &base,
                    &self.field.neg(&normalized_b[j]),
                );
                for (k, lower) in &lowers {
                    add_scaled(&self.field, &mut row, lower, &projective[j][*k]);
                }
                for (axis, &weight) in interval[2..].iter().enumerate() {
                    if weight != 0 {
                        add_scaled(
                            &self.field,
                            &mut derivative[axis],
                            &row,
                            &self.field.nth(weight.into()),
                        );
                    }
                }
            }
        }
        for row in &mut derivative {
            row.retain(|_, v| !self.field.is_zero(v));
        }
        Ok(derivative)
    }
}
