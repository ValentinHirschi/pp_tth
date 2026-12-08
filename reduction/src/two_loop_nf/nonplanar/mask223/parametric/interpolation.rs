//! Total-degree kinematic interpolation, with one independent dimension grid per prime.
use super::Key;
use rustred::algebra::reconstruct::Lift;
use std::collections::{BTreeMap, BTreeSet};
use symbolica::domains::Ring;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};

pub(super) type Image = BTreeMap<Key, Vec<(usize, u64)>>;
pub(super) type Polynomial = BTreeMap<Key, Vec<(usize, i64)>>;
pub(super) struct Shape {
    dimension_degree: usize,
    pub kinematics: Vec<(usize, usize)>,
}
impl Shape {
    pub fn new(dimension_degree: usize, kinematic_degree: usize) -> Result<Self, String> {
        if dimension_degree > 14 || kinematic_degree > 4 {
            return Err(
                "interpolation block exceeds the audited 15-element dot-product bound".into(),
            );
        }
        Ok(Self {
            dimension_degree,
            kinematics: (0..=kinematic_degree)
                .flat_map(|t| (0..=t).map(move |a| (a, t - a)))
                .collect(),
        })
    }
    pub fn nk(&self) -> usize {
        self.kinematics.len()
    }
    pub fn nd(&self) -> usize {
        self.dimension_degree + 1
    }
    pub fn points(&self) -> usize {
        self.nd() * self.nk()
    }
    pub fn powers(&self, i: usize) -> [usize; 3] {
        let (x, y) = self.kinematics[i % self.nk()];
        [i / self.nk(), x, y]
    }
}
pub(super) fn mul(x: u64, y: u64, p: u64) -> u64 {
    (u128::from(x) * u128::from(y) % u128::from(p)) as u64
}
pub(super) fn pow(mut x: u64, mut n: u64, p: u64) -> u64 {
    let mut a = 1;
    while n > 0 {
        if n & 1 == 1 {
            a = mul(a, x, p);
        }
        x = mul(x, x, p);
        n >>= 1;
    }
    a
}
fn inverse(a: &[Vec<u64>], p: u64) -> Result<Vec<Vec<u64>>, String> {
    let n = a.len();
    if a.iter().any(|v| v.len() != n) {
        return Err("nonsquare interpolation matrix".into());
    }
    let mut x: Vec<_> = a
        .iter()
        .enumerate()
        .map(|(i, v)| {
            let mut r = v.clone();
            r.extend((0..n).map(|j| u64::from(i == j)));
            r
        })
        .collect();
    for k in 0..n {
        let i = (k..n)
            .find(|&i| x[i][k] != 0)
            .ok_or("singular training Vandermonde matrix")?;
        x.swap(k, i);
        let inv = pow(x[k][k], p - 2, p);
        for e in &mut x[k] {
            *e = mul(*e, inv, p);
        }
        let pivot = x[k].clone();
        for (i, r) in x.iter_mut().enumerate() {
            if i == k || r[k] == 0 {
                continue;
            }
            let w = r[k];
            for (a, b) in r.iter_mut().zip(&pivot) {
                *a = (*a + p - mul(w, *b, p)) % p;
            }
        }
    }
    Ok(x.into_iter().map(|r| r[n..].to_vec()).collect())
}
fn dot(a: &[u64], b: impl Iterator<Item = u64>, p: u64) -> u64 {
    // At most fifteen products, each below 2^124.
    let z = a
        .iter()
        .copied()
        .zip(b)
        .map(|(a, b)| u128::from(a) * u128::from(b))
        .sum::<u128>();
    (z % u128::from(p)) as u64
}
pub(super) fn fit(
    shape: &Shape,
    p: u64,
    ds: &[u64],
    xy: &[(u64, u64)],
    values: BTreeMap<Key, Vec<u64>>,
) -> Result<Image, String> {
    if p >= 1 << 62 || ds.len() != shape.nd() || xy.len() != shape.nk() {
        return Err("invalid prime or interpolation grid".into());
    }
    let d_matrix: Vec<_> = ds
        .iter()
        .map(|&v| (0..ds.len()).map(|s| pow(v, s as u64, p)).collect())
        .collect();
    let c_matrix: Vec<_> = xy
        .iter()
        .map(|&(x, y)| {
            shape
                .kinematics
                .iter()
                .map(|&(i, j)| mul(pow(x, i as u64, p), pow(y, j as u64, p), p))
                .collect()
        })
        .collect();
    let d_inv = inverse(&d_matrix, p)?;
    let c_inv = inverse(&c_matrix, p)?;
    let mut image = Image::new();
    for (key, z) in values {
        if z.len() != shape.points() {
            return Err("short sample series".into());
        }
        let mut temp = vec![0; shape.points()];
        for (i, block) in z.chunks_exact(shape.nk()).enumerate() {
            for (j, c) in c_inv.iter().enumerate() {
                temp[i * shape.nk() + j] = dot(c, block.iter().copied(), p);
            }
        }
        let mut poly = vec![];
        for (k, d) in d_inv.iter().enumerate() {
            for t in 0..shape.nk() {
                let c = dot(d, temp[t..].iter().step_by(shape.nk()).copied(), p);
                if c != 0 {
                    poly.push((k * shape.nk() + t, c));
                }
            }
        }
        if !poly.is_empty() {
            image.insert(key, poly);
        }
    }
    Ok(image)
}
/// Group identical coefficient images before passing them to RustRed's native
/// Chinese remainder and reconstruction. An unstable lift requests another grid.
pub(super) fn validate_integer_lifts(
    primes: &[u64],
    images: &[Image],
) -> Result<Option<(Polynomial, usize)>, String> {
    if images.len() != primes.len() {
        return Err("one prime is required for each image".into());
    }
    let fields: Vec<_> = primes.iter().map(|&p| Zp64::new(p)).collect();
    let mut lifts = BTreeMap::<Vec<u64>, i64>::new();
    let mut polynomial = Polynomial::new();
    let keys = images
        .iter()
        .flat_map(|im| im.keys().copied())
        .collect::<BTreeSet<_>>();
    for key in keys {
        let sparse: Vec<_> = images.iter().map(|im| im.get(&key)).collect();
        let powers = sparse
            .iter()
            .filter_map(|v| *v)
            .flat_map(|v| v.iter().map(|(k, _)| *k))
            .collect::<BTreeSet<_>>();
        let mut terms = Vec::new();
        for i in powers {
            let residues: Vec<_> = sparse
                .iter()
                .map(|o| {
                    o.and_then(|v| v.binary_search_by_key(&i, |(k, _)| *k).ok().map(|j| v[j].1))
                        .unwrap_or(0)
                })
                .collect();
            let coefficient = if let Some(&value) = lifts.get(&residues) {
                value
            } else {
                let mut recovery = Lift::carrying();
                for (f, &c) in fields.iter().zip(&residues) {
                    recovery.add(f, &[f.to_element(c)], &[f.one()]);
                }
                let Some(r) = recovery.result() else {
                    return Ok(None);
                };
                if r.denominator.len() != 1
                    || r.denominator[0].to_string() != "1"
                    || r.numerator.len() != 1
                {
                    return Err("unexpected RustRed constant lift normalization".into());
                }
                let Ok(c) = r.numerator[0].to_string().parse::<i64>() else {
                    return Ok(None);
                };
                if primes
                    .iter()
                    .zip(&residues)
                    .any(|(&p, &v)| i128::from(c).rem_euclid(i128::from(p)) != i128::from(v))
                {
                    return Err("lifted signed coefficient fails its input primes".into());
                }
                lifts.insert(residues, c);
                c
            };
            if coefficient != 0 {
                terms.push((i, coefficient));
            }
        }
        if !terms.is_empty() {
            polynomial.insert(key, terms);
        }
    }
    Ok(Some((polynomial, lifts.len())))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn mixed_terms_and_missing_cells_roundtrip_across_two_primes() -> Result<(), String> {
        let shape = Shape::new(2, 2)?;
        let primes = [1_000_000_007, 1_000_000_009];
        let mut images = vec![];
        for &p in &primes {
            let ds = [17, 21, 31];
            let xy: Vec<_> = shape
                .kinematics
                .iter()
                .map(|&(i, j)| (29 + i as u64, 7 + j as u64))
                .collect();
            let mut a = vec![];
            let mut b = vec![];
            for d in ds {
                for &(x, y) in &xy {
                    a.push((3 * mul(mul(d, d, p), mul(x, y, p), p) + p - 7 * y) % p);
                    b.push(5);
                }
            }
            images.push(fit(
                &shape,
                p,
                &ds,
                &xy,
                BTreeMap::from([((1, 0), a), ((0, 1), b)]),
            )?);
        }
        let (polys, _) =
            validate_integer_lifts(&primes, &images)?.ok_or("test lift is unstable")?;
        let actual: Vec<_> = polys[&(1, 0)]
            .iter()
            .map(|&(i, c)| (shape.powers(i), c))
            .collect();
        assert_eq!(actual, vec![([0, 0, 1], -7), ([2, 1, 1], 3)]);
        assert_eq!(polys[&(0, 1)], vec![(0, 5)]);
        assert!(inverse(&[vec![1, 2], vec![2, 4]], primes[0]).is_err());
        Ok(())
    }
}
