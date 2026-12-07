//! Physical a,b derivatives of the gg triangle at fixed (v-u)² and fixed dimension.
//! Every tensor contraction is expanded into scalar integrals and reduced at the sample.

use crate::ibp::{Laporta, TRIANGLE_VARS, triangle_source_masses};
use rustred::algebra::reconstruct::rational_image;
use std::collections::BTreeSet;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::domains::{Field, Ring, RingOps};
use symbolica::prelude::Rational;

/// Scalar triangle, three bubbles and one representative of the equal massive tadpoles.
/// Translation of k equates the two massive one-line integrals.
pub const TRIANGLE_BASIS: [[i16; 3]; 5] = [[1, 1, 1], [1, 1, 0], [1, 0, 1], [0, 1, 1], [0, 1, 0]];
pub const PHYSICAL_MASS_RATIO: (i64, i64) = (1_562_500, 3_003_289);

pub struct TriangleConnection {
    pub laporta: Laporta<3>,
    mass_ratio: (i64, i64),
    heavy_origin: bool,
}

impl TriangleConnection {
    pub fn new(mass_ratio: (i64, i64)) -> Result<Self, String> {
        Self::with_origin(mass_ratio, false)
    }
    /// Three massive propagators feeding two off-shell gluon legs, a=s and b=u.
    pub fn closed_top(mass_ratio: (i64, i64)) -> Result<Self, String> {
        Self::with_origin(mass_ratio, true)
    }
    fn with_origin(mass_ratio: (i64, i64), heavy_origin: bool) -> Result<Self, String> {
        let mut demand = BTreeSet::new();
        for master in TRIANGLE_BASIS {
            for j in 1..3 {
                if master[j] <= 0 {
                    continue;
                }
                let mut dotted = master;
                dotted[j] += 1;
                demand.insert(dotted);
                for k in 0..3 {
                    let mut term = dotted;
                    term[k] -= 1;
                    demand.insert(term);
                }
            }
        }
        demand.extend(TRIANGLE_BASIS);
        let source = triangle_source_masses(mass_ratio, heavy_origin)?;
        let laporta = Laporta::new(
            &source,
            &TRIANGLE_VARS,
            &demand.into_iter().collect::<Vec<_>>(),
        )?;
        for m in &laporta.masters {
            if !TRIANGLE_BASIS.contains(m) && m != &[0, 0, 1] && !(heavy_origin && m == &[1, 0, 0])
            {
                return Err(format!("unexpected triangle master {m:?}"));
            }
        }
        Ok(Self {
            laporta,
            mass_ratio,
            heavy_origin,
        })
    }

    /// Return both connection matrices flattened in (axis=a,b, master row, master column) order.
    pub fn sample(&self, prime: u64, point: &[u64]) -> Result<Vec<u64>, String> {
        self.sample_with_pivots(prime, point, false)
    }

    pub fn sample_with_pivots(
        &self,
        prime: u64,
        point: &[u64],
        reference: bool,
    ) -> Result<Vec<u64>, String> {
        let tab = self.laporta.residue_table(prime, point, reference)?;
        self.project(prime, point, &tab.targets, &tab.masters, &tab.values, false)
    }

    pub fn index_rules(&self) -> Result<crate::parametric::ParametricProbe<3>, String> {
        self.laporta.index_rules([[1, 0, 0], [1, 1, 0], [1, 0, 1]])
    }

    /// Independent index-rule evaluation. Each two-line pinch differentiates along its sole
    /// invariant, so no auxiliary spectator numerator is needed on the reduced right-hand side.
    pub fn sample_parametric(
        &self,
        rules: &crate::parametric::ParametricProbe<3>,
        prime: u64,
        point: &[u64],
    ) -> Result<Vec<u64>, String> {
        let relevant: Vec<_> = self
            .laporta
            .targets
            .iter()
            .copied()
            .filter(|n| n.iter().all(|&x| x >= 0))
            .collect();
        let (table, _) = rules.table(
            prime,
            point,
            &relevant,
            &self.laporta.masters,
            crate::parametric::Projection::Full,
        )?;
        self.project(prime, point, &relevant, &self.laporta.masters, &table, true)
    }

    fn project(
        &self,
        prime: u64,
        point: &[u64],
        targets: &[[i16; 3]],
        masters: &[[i16; 3]],
        table: &[Vec<u64>],
        local_pinches: bool,
    ) -> Result<Vec<u64>, String> {
        let f = Zp64::new(prime);
        let a = f.to_element(point[1]);
        let b = f.to_element(point[2]);
        let two = f.to_element(2);
        let mass_difference = f.to_element(u64::from(!self.heavy_origin));
        let h = rational_image(&Rational::from(self.mass_ratio), &f)
            .ok_or("mass ratio denominator vanishes")?;
        let uv = f.div(&f.sub(&f.add(&a, &b), &h), &two);
        let twice_det = f.mul(&two, &f.sub(&f.mul(&a, &b), &f.mul(&uv, &uv)));
        if f.is_zero(&twice_det) {
            return Err("singular external Gram for triangle derivative".into());
        }
        let mut values = Vec::with_capacity(2 * TRIANGLE_BASIS.len().pow(2));
        // At fixed q=v-u displace both u and v by w=A u+B v. For partial_a,
        // 2u.w=1 and 2v.w=0; partial_b interchanges the two conditions.
        for (axis, [aa, bb]) in [[b, f.neg(&uv)], [f.neg(&uv), a]].into_iter().enumerate() {
            let aa = f.div(&aa, &twice_det);
            let bb = f.div(&bb, &twice_det);
            let linear = [f.neg(&f.add(&aa, &bb)), aa, bb];
            let base = f.add(
                &f.mul(&aa, &f.sub(&mass_difference, &a)),
                &f.mul(&bb, &f.sub(&mass_difference, &b)),
            );
            for master in TRIANGLE_BASIS {
                let mut coeffs = vec![f.zero(); TRIANGLE_BASIS.len()];
                if local_pinches && master != [1, 1, 1] {
                    // At fixed h the heavy-heavy bubble and tadpoles are constant. For the
                    // active massless-heavy bubble B(z), differentiate the actual integrand:
                    // 2z B' = -B + I(0,2) - (m1²-m0²+z)I(1,2).
                    if master[0] == 1 && master[axis + 1] == 1 {
                        let j = axis + 1;
                        let z = if axis == 0 { a } else { b };
                        if f.is_zero(&z) {
                            return Err("singular two-point differential coordinate".into());
                        }
                        let mut dot = master;
                        dot[j] += 1;
                        let mut td = dot;
                        td[0] = 0;
                        let denom = f.mul(&two, &z);
                        for (n, w) in [
                            (master, f.neg(&f.one())),
                            (td, f.one()),
                            (dot, f.neg(&f.add(&mass_difference, &z))),
                        ] {
                            let row = targets
                                .iter()
                                .position(|&t| t == n)
                                .ok_or("missing index-derivative pinch")?;
                            for (m, &v) in masters.iter().zip(&table[row]) {
                                let rep =
                                    if m == &[0, 0, 1] || (self.heavy_origin && m == &[1, 0, 0]) {
                                        [0, 1, 0]
                                    } else {
                                        *m
                                    };
                                let slot = TRIANGLE_BASIS
                                    .iter()
                                    .position(|&m| m == rep)
                                    .ok_or("unknown triangle master")?;
                                coeffs[slot] = f.add(
                                    &coeffs[slot],
                                    &f.div(&f.mul(&w, &f.to_element(v)), &denom),
                                );
                            }
                        }
                    }
                    values.extend(coeffs.iter().map(|v| f.from_element(v)));
                    continue;
                }
                for j in 1..3 {
                    if master[j] == 0 {
                        continue;
                    }
                    let power = f.to_element(master[j] as u64);
                    let mut dotted = master;
                    dotted[j] += 1;
                    let mut add = |target: [i16; 3], weight| -> Result<(), String> {
                        let row = targets
                            .iter()
                            .position(|&t| t == target)
                            .ok_or("absent derivative target")?;
                        for (m, &value) in masters.iter().zip(&table[row]) {
                            let representative =
                                if m == &[0, 0, 1] || (self.heavy_origin && m == &[1, 0, 0]) {
                                    [0, 1, 0]
                                } else {
                                    *m
                                };
                            let slot = TRIANGLE_BASIS
                                .iter()
                                .position(|m| *m == representative)
                                .ok_or("absent derivative master")?;
                            let w = f.mul(&power, &weight);
                            coeffs[slot] = f.sub(&coeffs[slot], &f.mul(&w, &f.to_element(value)));
                        }
                        Ok(())
                    };
                    let constant = if j == axis + 1 {
                        f.add(&base, &f.one())
                    } else {
                        base
                    };
                    add(dotted, constant)?;
                    for (k, &w) in linear.iter().enumerate() {
                        let mut target = dotted;
                        target[k] -= 1;
                        add(target, w)?;
                    }
                }
                values.extend(coeffs.iter().map(|v| f.from_element(v)));
            }
        }
        Ok(values)
    }

    pub fn labels() -> Vec<String> {
        let name = |i: [i16; 3]| format!("{}{}{}", i[0], i[1], i[2]);
        ["a", "b"]
            .iter()
            .flat_map(|axis| {
                TRIANGLE_BASIS.into_iter().flat_map(move |row| {
                    TRIANGLE_BASIS
                        .into_iter()
                        .map(move |col| format!("d{}_d{}_from_{}", name(row), axis, name(col)))
                })
            })
            .collect()
    }
}
