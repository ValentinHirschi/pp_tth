//! Parameter moments for irreducible scalar products. Completing the square
//! in the Feynman-parameter integral gives a pair contraction −2 v·w in
//! D+2; an unpaired 2k·v gives Σ_j (2 r_j·v) a_j I_{D+2}(a+ej).
//! Only the stable scalar corners ever need a dimension recurrence.

use super::algebra::{add_scaled, linear};
use super::{Expansion, ScalarBank};
use crate::families::{Family, Mass, ScalarSector, Shift, square};
use crate::numerator::Coordinate;
use symbolica::domains::Field;

#[derive(Clone, Copy)]
enum Numerator {
    Quadratic(Shift, Mass),
    Linear(Shift),
}

impl<F: Field> ScalarBank<'_, F> {
    fn twice_dot(&self, a: Shift, b: Shift) -> F::Element {
        let ab: Shift = std::array::from_fn(|i| a[i] + b[i]);
        let (s, x, y) = (square(ab), square(a), square(b));
        linear(
            &self.field,
            std::array::from_fn(|i| s[i] - x[i] - y[i]),
            &self.invariants,
        )
    }
    fn mass(&self, mass: Mass) -> F::Element {
        match mass {
            Mass::Zero => self.field.zero(),
            Mass::Top => self.field.one(),
            Mass::Higgs => self.invariants[1].clone(),
        }
    }

    /// Input powers refer to all physical propagators, followed by the ISP
    /// slots in projection-coordinate order. All ISPs must be numerators.
    pub fn reduce_target(
        &mut self,
        family: &Family,
        coordinates: &[Coordinate; 5],
        powers: &[i16],
    ) -> Result<Expansion<F::Element>, String> {
        let n = family.propagators.len();
        if powers.len()
            != n + coordinates
                .iter()
                .filter(|v| matches!(v, Coordinate::Isp(_)))
                .count()
        {
            return Err("signed powers have the wrong physical/ISP layout".into());
        }
        let mut factors = Vec::new();
        for (&a, p) in powers[..n].iter().zip(&family.propagators) {
            if a < 0 {
                factors.extend(std::iter::repeat_n(
                    Numerator::Quadratic(p.shift, p.mass),
                    usize::from(a.unsigned_abs()),
                ));
            }
        }
        let mut isps = powers[n..].iter();
        for &coordinate in coordinates {
            match coordinate {
                Coordinate::Propagator(i) if i >= n => {
                    return Err("invalid physical coordinate slot".into());
                }
                Coordinate::Propagator(_) => (),
                Coordinate::Isp(i) => {
                    let &a = isps.next().unwrap();
                    if a > 0 || i > 4 {
                        return Err("ISPs must be polynomial in k² and 2k·p_i".into());
                    }
                    let q = if i == 0 {
                        Numerator::Quadratic([0; 4], Mass::Zero)
                    } else {
                        Numerator::Linear(std::array::from_fn(|j| i16::from(j + 1 == i)))
                    };
                    factors.extend(std::iter::repeat_n(q, usize::from(a.unsigned_abs())));
                }
            }
        }
        let physical = powers[..n]
            .iter()
            .map(|&a| a.max(0) as u16)
            .collect::<Vec<_>>();
        self.polynomial(family, &physical, &factors, &mut Vec::new())
    }

    fn polynomial(
        &mut self,
        f: &Family,
        a: &[u16],
        factors: &[Numerator],
        linear_factors: &mut Vec<Shift>,
    ) -> Result<Expansion<F::Element>, String> {
        let Some(anchor) = a.iter().position(|&e| e > 0) else {
            return Ok(Expansion::new());
        };
        let Some((&first, rest)) = factors.split_first() else {
            return self.tensor_moment(f, a, linear_factors, 0);
        };
        match first {
            Numerator::Linear(v) => {
                linear_factors.push(v);
                let ans = self.polynomial(f, a, rest, linear_factors);
                linear_factors.pop();
                ans
            }
            Numerator::Quadratic(r, m) => {
                let mut lower = a.to_vec();
                lower[anchor] -= 1;
                let mut out = self.polynomial(f, &lower, rest, linear_factors)?;
                let base = f.propagators[anchor];
                let v = std::array::from_fn(|i| r[i] - base.shift[i]);
                if v != [0; 4] {
                    linear_factors.push(v);
                    let row = self.polynomial(f, a, rest, linear_factors)?;
                    linear_factors.pop();
                    add_scaled(&self.field, &mut out, &row, &self.field.one());
                }
                let (s, t) = (square(r), square(base.shift));
                let mut constant = linear(
                    &self.field,
                    std::array::from_fn(|i| s[i] - t[i]),
                    &self.invariants,
                );
                self.field.add_assign(
                    &mut constant,
                    self.field.sub(&self.mass(base.mass), &self.mass(m)),
                );
                if !self.field.is_zero(&constant) {
                    let row = self.polynomial(f, a, rest, linear_factors)?;
                    add_scaled(&self.field, &mut out, &row, &constant);
                }
                out.retain(|_, v| !self.field.is_zero(v));
                Ok(out)
            }
        }
    }

    fn tensor_moment(
        &mut self,
        f: &Family,
        a: &[u16],
        vectors: &[Shift],
        shift: u16,
    ) -> Result<Expansion<F::Element>, String> {
        let Some((&first, rest)) = vectors.split_first() else {
            let positive: Vec<_> = (0..a.len()).filter(|&i| a[i] > 0).collect();
            let sub = Family {
                propagators: positive.iter().map(|&i| f.propagators[i]).collect(),
            };
            let (key, order) = ScalarSector::with_slots(&sub);
            let id = *self
                .catalog
                .index
                .get(&key)
                .ok_or("unknown numerator pinch")?;
            return self.reduce_to_base(
                shift,
                id,
                order.into_iter().map(|i| a[positive[i]]).collect(),
            );
        };
        let next = shift
            .checked_add(1)
            .ok_or("tensor rank exceeds the supported dimension range")?;
        let mut out = Expansion::new();
        for (j, &b) in a.iter().enumerate() {
            if b == 0 {
                continue;
            }
            let c = self.field.mul(
                &self.twice_dot(first, f.propagators[j].shift),
                &self.field.nth(b.into()),
            );
            if self.field.is_zero(&c) {
                continue;
            }
            let mut dot = a.to_vec();
            dot[j] = dot[j]
                .checked_add(1)
                .ok_or("dotted numerator power overflow")?;
            let row = self.tensor_moment(f, &dot, rest, next)?;
            add_scaled(&self.field, &mut out, &row, &c);
        }
        for (j, &other) in rest.iter().enumerate() {
            let c = self.field.neg(&self.twice_dot(first, other));
            if self.field.is_zero(&c) {
                continue;
            }
            let mut remaining = rest.to_vec();
            remaining.remove(j);
            let row = self.tensor_moment(f, a, &remaining, next)?;
            add_scaled(&self.field, &mut out, &row, &c);
        }
        out.retain(|_, v| !self.field.is_zero(v));
        Ok(out)
    }

    pub(super) fn reduce_to_base(
        &mut self,
        shift: u16,
        id: usize,
        a: Vec<u16>,
    ) -> Result<Expansion<F::Element>, String> {
        let local = self.reduce_id(shift, id, a)?;
        if shift == 0 {
            return Ok(local);
        }
        let mut out = Expansion::new();
        for (c, v) in local {
            let row = self.lower_corner(shift, c)?;
            add_scaled(&self.field, &mut out, &row, &v);
        }
        out.retain(|_, v| !self.field.is_zero(v));
        Ok(out)
    }

    fn lower_corner(&mut self, shift: u16, column: usize) -> Result<Expansion<F::Element>, String> {
        if shift == 0 {
            return Ok(Expansion::from([(column, self.field.one())]));
        }
        if let Some(row) = self.shifted_corners.get(&(shift, column)) {
            return Ok(row.clone());
        }
        let id = self.masters[column];
        let n = self.catalog.sectors[id].key.masses.len();
        let inv = self.geometry[id]
            .inverse
            .as_ref()
            .ok_or("cannot dimension-shift a singular master")?;
        let b: Vec<_> = inv
            .iter()
            .map(|r| self.field.sum(r.iter().cloned()))
            .collect();
        let sum = self.field.sum(b.iter().cloned());
        let lower = shift - 1;
        let denom = self.field.mul(
            &sum,
            &self.field.add(
                &self.dimension_at(lower),
                &self.field.nth((1i64 - n as i64).into()),
            ),
        );
        if self.field.is_zero(&denom) {
            return Err("singular dimension-shift divisor".into());
        }
        let mut out = self.lower_corner(lower, column)?;
        for (i, c) in b.iter().enumerate() {
            if self.field.is_zero(c) {
                continue;
            }
            let mut a = vec![1; n];
            a[i] = 0;
            let row = self.reduce_to_base(lower, id, a)?;
            add_scaled(&self.field, &mut out, &row, c);
        }
        let factor = self.field.neg(&self.field.inv(&denom));
        out.retain(|_, value| {
            self.field.mul_assign(value, &factor);
            !self.field.is_zero(value)
        });
        self.shifted_corners.insert((shift, column), out.clone());
        Ok(out)
    }
}
