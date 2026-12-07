//! Exact, independent expansion of ∂_loop·(vector × integrand) in the eleven scalar coordinates.
use super::{Geometry, Integral, Poly, Q, monomial, top};
use crate::two_loop_nf::nonplanar::Chord;
use serde_json::{Value, json};
use std::collections::BTreeMap;

// Constant then k²,l²,k·l,k·p1,k·p2,k·t,k·tb,l·p1,l·p2,l·t,l·tb.
type Affine = [Q; 12];
pub(super) type RawRow = BTreeMap<Integral, [Q; 2]>;
fn zero() -> Affine {
    std::array::from_fn(|_| Q::from(0))
}
fn accumulate(dst: &mut Affine, src: &Affine, v: &Q) {
    if v != &0 {
        for (a, b) in dst.iter_mut().zip(src) {
            *a += v.clone() * b;
        }
    }
}
fn ext_dot(g: &Geometry, i: usize, j: usize) -> Affine {
    let (i, j) = (i.min(j), i.max(j));
    let mut a = zero();
    if i >= 2 {
        a[0] = g.g[i - 2][j - 2].clone();
    } else {
        let slot = match (i, j) {
            (0, 0) => 0,
            (1, 1) => 1,
            (0, 1) => 2,
            (0, j) => 3 + j - 2,
            (1, j) => 7 + j - 2,
            _ => unreachable!(),
        };
        a[1 + slot] = Q::from(1);
    }
    a
}
fn inverse(coords: &[Affine; 11]) -> Result<[Affine; 11], String> {
    // W=b+A S. The RHS columns are −b, followed by the unit matrix in the physical W coordinates.
    let mut matrix: Vec<Vec<Q>> = coords
        .iter()
        .enumerate()
        .map(|(i, c)| {
            let mut row = c[1..].to_vec();
            row.push(-c[0].clone());
            row.extend((0..11).map(|j| Q::from(usize::from(j == i))));
            row
        })
        .collect();
    for k in 0..11 {
        let found = (k..11)
            .find(|&j| matrix[j][k] != 0)
            .ok_or("singular eleven-product physical coordinate map")?;
        matrix.swap(k, found);
        let pivot = matrix[k][k].clone();
        for v in &mut matrix[k][k..] {
            *v /= &pivot;
        }
        let m = matrix[k].clone();
        for (i, row) in matrix.iter_mut().enumerate() {
            if i != k {
                let c = row[k].clone();
                if c != 0 {
                    for (v, t) in row[k..].iter_mut().zip(&m[k..]) {
                        *v -= c.clone() * t;
                    }
                }
            }
        }
    }
    Ok(std::array::from_fn(|i| {
        std::array::from_fn(|j| matrix[i][11 + j].clone())
    }))
}
pub(super) struct Derivatives {
    linear: Vec<Vec<Affine>>,
}
impl Derivatives {
    pub(super) fn new(g: &Geometry, chords: &[Chord]) -> Result<Self, String> {
        if chords.len() != 8 {
            return Err("eight quadratic forms required".into());
        }
        let mut coords: [Affine; 11] = std::array::from_fn(|_| zero());
        let mut raw: Vec<Vec<Affine>> =
            (0..12).map(|_| (0..11).map(|_| zero()).collect()).collect();
        for (line, (mass, r)) in chords.iter().enumerate() {
            for i in 0..6 {
                for j in 0..6 {
                    accumulate(&mut coords[line], &ext_dot(g, i, j), &Q::from(r[i] * r[j]));
                }
                for k in 0..2 {
                    for j in 0..6 {
                        accumulate(
                            &mut raw[2 * i + k][line],
                            &ext_dot(g, i, j),
                            &Q::from(2 * r[k] * r[j]),
                        );
                    }
                }
            }
            if mass == "top" {
                coords[line][0] -= 1;
            }
        }
        for (i, (k, p)) in [(0, 4usize), (0, 5), (1, 3)].into_iter().enumerate() {
            coords[8 + i] = ext_dot(g, k, p);
            for j in 0..6 {
                raw[2 * j + k][8 + i] = ext_dot(g, j, p);
            }
        }
        let scalar = inverse(&coords)?;
        for op in &mut raw {
            for entry in op {
                let old = entry.clone();
                let mut converted = zero();
                converted[0] = old[0].clone();
                for j in 0..11 {
                    accumulate(&mut converted, &scalar[j], &old[j + 1]);
                }
                *entry = converted;
            }
        }
        Ok(Self { linear: raw })
    }
    pub(super) fn row(&self, velocity: &Poly, n: i16) -> RawRow {
        self.shifted(velocity, [0, 0, n])
    }
    pub(super) fn shifted(&self, velocity: &Poly, shift: [i16; 3]) -> RawRow {
        let mut row = RawRow::new();
        let mut add = |key: Integral, degree: usize, value: Q| {
            if value != 0 {
                row.entry(key).or_insert_with(|| [Q::from(0), Q::from(0)])[degree] += value;
            }
        };
        for (&(x, y, z, op), weight) in velocity {
            let seed = monomial(x + shift[0], y + shift[1], z + shift[2]);
            if op == 0 || op == 3 {
                add(seed, 1, weight.clone());
            }
            for (i, &pow) in seed.iter().enumerate() {
                if pow == 0 {
                    continue;
                }
                let a = -weight.clone() * pow;
                let mut raised = seed;
                raised[i] += 1;
                let d = &self.linear[op][i];
                add(raised, 0, a.clone() * &d[0]);
                for (j, v) in d[1..].iter().enumerate() {
                    if v != &0 {
                        let mut key = raised;
                        key[j] -= 1;
                        add(key, 0, a.clone() * v);
                    }
                }
            }
        }
        row.retain(|_, c| c[0] != 0 || c[1] != 0);
        row
    }
}
pub(super) fn rows(g: &Geometry, chords: &[Chord], velocity: &Poly) -> Result<Vec<RawRow>, String> {
    let derivatives = Derivatives::new(g, chords)?;
    let q = g.quartic();
    let mut rows = vec![];
    for n in 0..=3i16 {
        let row = derivatives.row(velocity, n);
        let actual: RawRow = row
            .iter()
            .filter(|(k, _)| top(k))
            .map(|(a, b)| (*a, b.clone()))
            .collect();
        let mut expected = RawRow::new();
        for (j, qj) in q.iter().enumerate() {
            if qj != &0 {
                let j = j as i16;
                expected.insert(
                    monomial(0, 0, n + j - 1),
                    [qj.clone() * (n - 2 * j), qj.clone() * j / 2i32],
                );
            }
        }
        if actual != expected {
            return Err(format!(
                "exact uncut loop divergence at n={n} disagrees on top: {} actual vs {} predicted rows; first discrepancy {:?}",
                actual.len(),
                expected.len(),
                actual
                    .iter()
                    .find(|(k, v)| expected.get(*k) != Some(*v))
                    .map(|(k, v)| (k, v.map_ref_string()))
            ));
        }
        rows.push(row);
    }
    Ok(rows)
}
trait CoeffDisplay {
    fn map_ref_string(&self) -> [String; 2];
}
impl CoeffDisplay for [Q; 2] {
    fn map_ref_string(&self) -> [String; 2] {
        [self[0].to_string(), self[1].to_string()]
    }
}
pub(super) fn document(g: &Geometry, chords: &[Chord]) -> Result<Value, String> {
    let velocity = g.polynomials()?;
    let all = rows(g, chords, &velocity)?;
    let mut records = vec![];
    for (n, row) in all.iter().enumerate() {
        let top_terms: Vec<_> = row
            .iter()
            .filter(|(k, _)| top(k))
            .map(|(k, v)| json!([k, v.map_ref_string()]))
            .collect();
        let proper: Vec<_> = row
            .iter()
            .filter(|(k, _)| !top(k))
            .map(|(k, v)| json!([k, v.map_ref_string()]))
            .collect();
        records.push(json!({"moment_power":n+3,"top_terms":top_terms,"proper_daughters":proper}));
    }
    Ok(
        json!({"variable":"d","coefficient_order":["constant","d"],"equation":"sum_i [constant_i + d*slope_i] I_i = 0","three_top_moment_powers":[0,1,2],"quartic_low_to_high":g.quartic().map(|q|q.to_string()),"velocity_polynomial":velocity.iter().map(|(&(x,y,z,op),q)|json!([op,[x,y,z],q.to_string()])).collect::<Vec<_>>(),"exact_interpolation_holdouts":3,"uncut_rows":records}),
    )
}
