//! For Y_ij = mi²+mj²−(ri−rj)² the IBP with vector k+ri reads
//! Σ_j Y_ij a_j I(a+ej) = (D−Σa) I(a) − Σ_j a_j I(a+ej−ei).
//! The identities below use only this system and its Feynman-parameter
//! homogeneity. Degenerate cuts retain their lower-sector contributions.

use super::algebra::{add_scaled, eliminate};
use super::{Expansion, Rule, ScalarBank};
use std::collections::BTreeMap;
use symbolica::domains::Field;

fn shifted(a: &[u16], added: usize, removed: usize) -> Result<Vec<u16>, String> {
    let mut b = a.to_vec();
    b[removed] = b[removed]
        .checked_sub(1)
        .ok_or("negative power in a populated sector")?;
    b[added] = b[added]
        .checked_add(1)
        .ok_or("denominator power overflow")?;
    Ok(b)
}

fn compositions(total: u32, length: usize) -> Result<Vec<Vec<u16>>, String> {
    fn append(
        total: u32,
        n: usize,
        prefix: &mut Vec<u16>,
        dest: &mut Vec<Vec<u16>>,
    ) -> Result<(), String> {
        if n == 1 {
            prefix.push(total.try_into().map_err(|_| "denominator power overflow")?);
            dest.push(prefix.clone());
            prefix.pop();
        } else {
            for next in 1..=total + 1 - n as u32 {
                prefix.push(next.try_into().map_err(|_| "denominator power overflow")?);
                append(total - next, n - 1, prefix, dest)?;
                prefix.pop();
            }
        }
        Ok(())
    }
    let mut powers = Vec::new();
    append(total, length, &mut Vec::new(), &mut powers)?;
    Ok(powers)
}

impl<F: Field> ScalarBank<'_, F> {
    pub(super) fn dimension_at(&self, shift: u16) -> F::Element {
        self.field.add(
            &self.dimension,
            &self.field.nth((2 * u32::from(shift)).into()),
        )
    }

    pub(super) fn reduce_id(
        &mut self,
        shift: u16,
        id: usize,
        a: Vec<u16>,
    ) -> Result<Expansion<F::Element>, String> {
        if let Some(drop) = a.iter().position(|&n| n == 0) {
            let pinch = &self.catalog.sectors[id].pinches[drop];
            let next = pinch.slots.iter().map(|&s| a[s]).collect();
            return self.reduce_id(shift, pinch.sector, next);
        }
        if let Some(answer) = self.cache.get(&(shift, id, a.clone())) {
            return Ok(answer.clone());
        }
        let one = self.field.one();
        let mut answer = Expansion::new();
        match self.geometry[id].rule.clone() {
            Rule::Scaleless => (),
            Rule::Translation { vector } => {
                // A flat direction of the Lee–Pomeransky polynomial gives
                // Σ_i v_i I(b−ei)=0. With b=a+ej this reaches a pinch.
                let j = vector.iter().position(|x| !self.field.is_zero(x)).unwrap();
                for (i, w) in vector.iter().enumerate() {
                    if i == j || self.field.is_zero(w) {
                        continue;
                    }
                    let row = self.reduce_id(shift, id, shifted(&a, j, i)?)?;
                    add_scaled(
                        &self.field,
                        &mut answer,
                        &row,
                        &self.field.neg(&self.field.div(w, &vector[j])),
                    );
                }
            }
            Rule::CayleyNull { vector } => {
                let support: Vec<_> = vector
                    .iter()
                    .enumerate()
                    .filter(|(_, w)| !self.field.is_zero(w))
                    .map(|(i, _)| i)
                    .collect();
                let total = a.iter().map(|&n| u32::from(n)).sum::<u32>();
                if support.len() == 1 {
                    let i = support[0];
                    let denom = self.field.sub(
                        &self.dimension_at(shift),
                        &self.field.nth((total + u32::from(a[i])).into()),
                    );
                    if self.field.is_zero(&denom) {
                        return Err("singular dimensional IBP divisor".into());
                    }
                    for j in 0..a.len() {
                        if j == i {
                            continue;
                        }
                        let row = self.reduce_id(shift, id, shifted(&a, j, i)?)?;
                        add_scaled(
                            &self.field,
                            &mut answer,
                            &row,
                            &self.field.div(&self.field.nth(a[j].into()), &denom),
                        );
                    }
                } else {
                    self.reduce_null_level(shift, id, total, &vector)?;
                    return self
                        .cache
                        .get(&(shift, id, a))
                        .cloned()
                        .ok_or_else(|| "missing Cayley-null solution".into());
                }
            }
            rule => {
                if let Some(j) = a.iter().position(|&p| p > 1) {
                    let mut base = a.clone();
                    base[j] -= 1;
                    let total = base.iter().map(|&n| u32::from(n)).sum::<u32>();
                    let inverse = self.geometry[id].inverse.as_ref().unwrap()[j].clone();
                    let ij = self.field.inv(&self.field.nth(base[j].into()));
                    let base_row = self.reduce_id(shift, id, base.clone())?;
                    for (i, q) in inverse.iter().enumerate() {
                        if self.field.is_zero(q) {
                            continue;
                        }
                        let scale = self.field.mul(&ij, q);
                        let diagonal = self.field.sub(
                            &self.dimension_at(shift),
                            &self.field.nth((total + u32::from(base[i])).into()),
                        );
                        add_scaled(
                            &self.field,
                            &mut answer,
                            &base_row,
                            &self.field.mul(&scale, &diagonal),
                        );
                        for k in 0..base.len() {
                            if k == i {
                                continue;
                            }
                            let row = self.reduce_id(shift, id, shifted(&base, k, i)?)?;
                            let weight = self
                                .field
                                .neg(&self.field.mul(&scale, &self.field.nth(base[k].into())));
                            add_scaled(&self.field, &mut answer, &row, &weight);
                        }
                    }
                } else {
                    match rule {
                        Rule::Master { column } => {
                            answer.insert(column, one);
                        }
                        Rule::VanishingGram { row_sums } => {
                            // B=1ᵀY⁻¹1=0 in the inverse dimension-shift identity.
                            for (i, w) in row_sums.iter().enumerate() {
                                if self.field.is_zero(w) {
                                    continue;
                                }
                                let mut b = a.clone();
                                b[i] = 0;
                                let row = self.reduce_id(shift, id, b)?;
                                add_scaled(&self.field, &mut answer, &row, &self.field.neg(w));
                            }
                        }
                        _ => unreachable!(),
                    }
                }
            }
        }
        answer.retain(|_, c| !self.field.is_zero(c));
        self.cache.insert((shift, id, a), answer.clone());
        Ok(answer)
    }

    // A general Cayley null vector eliminates all (Σa+1)-level integrals.
    // At fixed Σa solve only the finite set of positive compositions in this
    // sector. Every inhomogeneity is in a strictly smaller sector.
    fn reduce_null_level(
        &mut self,
        shift: u16,
        id: usize,
        total: u32,
        v: &[F::Element],
    ) -> Result<(), String> {
        let all = compositions(total, v.len())?;
        let positions: BTreeMap<_, _> = all
            .iter()
            .enumerate()
            .map(|(i, a)| (a.clone(), i))
            .collect();
        let n = all.len();
        let master_count = self.masters.len();
        let mut block = vec![vec![self.field.zero(); n + master_count]; n];
        let sum = self.field.sum(v.iter().cloned());
        let common = self.field.mul(
            &self
                .field
                .sub(&self.dimension_at(shift), &self.field.nth(total.into())),
            &sum,
        );
        for (r, a) in all.iter().enumerate() {
            block[r][r] = common.clone();
            for (i, w) in v.iter().enumerate() {
                if self.field.is_zero(w) {
                    continue;
                }
                for (j, &power) in a.iter().enumerate() {
                    let weight = self.field.mul(w, &self.field.nth(power.into()));
                    let b = shifted(a, j, i)?;
                    if let Some(&c) = positions.get(&b) {
                        self.field.sub_assign(&mut block[r][c], weight);
                    } else {
                        let lower = self.reduce_id(shift, id, b)?;
                        for (col, value) in lower {
                            self.field
                                .add_mul_assign(&mut block[r][n + col], &weight, &value);
                        }
                    }
                }
            }
        }
        if eliminate(&self.field, &mut block, n).len() != n {
            return Err(format!(
                "singular Cayley-null IBP at sector {id}, sum of powers {total}"
            ));
        }
        for (a, row) in all.into_iter().zip(block) {
            let answer = row
                .into_iter()
                .skip(n)
                .enumerate()
                .filter(|(_, v)| !self.field.is_zero(v))
                .collect();
            self.cache.insert((shift, id, a), answer);
        }
        Ok(())
    }
}
