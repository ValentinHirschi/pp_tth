//! Physical a,b derivatives of the gg triangle at fixed (v-u)² and fixed dimension.
//! Every tensor contraction is expanded into scalar integrals and reduced at the sample.

use crate::ibp::{Laporta, TRIANGLE_VARS, triangle_source};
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
}

impl TriangleConnection {
    pub fn new(mass_ratio: (i64, i64)) -> Result<Self, String> {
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
        let source = triangle_source(mass_ratio)?;
        let laporta = Laporta::new(
            &source,
            &TRIANGLE_VARS,
            &demand.into_iter().collect::<Vec<_>>(),
        )?;
        for m in &laporta.masters {
            if !TRIANGLE_BASIS.contains(m) && m != &[0, 0, 1] {
                return Err(format!("unexpected triangle master {m:?}"));
            }
        }
        Ok(Self {
            laporta,
            mass_ratio,
        })
    }

    /// Return both connection matrices flattened in (axis=a,b, master row, master column) order.
    pub fn sample(&self, prime: u64, point: &[u64]) -> Result<Vec<u64>, String> {
        let tab = self.laporta.table(prime, point)?;
        let f = Zp64::new(prime);
        let a = f.to_element(point[1]);
        let b = f.to_element(point[2]);
        let two = f.to_element(2);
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
                &f.mul(&aa, &f.sub(&f.one(), &a)),
                &f.mul(&bb, &f.sub(&f.one(), &b)),
            );
            for master in TRIANGLE_BASIS {
                let mut coeffs = vec![f.zero(); TRIANGLE_BASIS.len()];
                for j in 1..3 {
                    if master[j] == 0 {
                        continue;
                    }
                    let power = f.to_element(master[j] as u64);
                    let mut dotted = master;
                    dotted[j] += 1;
                    let mut add = |target: [i16; 3], weight| -> Result<(), String> {
                        let row = tab
                            .targets
                            .iter()
                            .position(|&t| t == target)
                            .ok_or("absent derivative target")?;
                        for (m, &value) in tab.masters.iter().zip(&tab.values[row]) {
                            let representative = if m == &[0, 0, 1] { [0, 1, 0] } else { *m };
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
