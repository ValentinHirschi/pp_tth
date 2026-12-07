//! Independent d-dimensional full-space pairing and beta-parameter integration at exact rational d.
use super::algebra::{Key, Polynomial};
use super::project::{Chart, Directions, Expansion, Outer};
use rug::Rational as Q;
use rug::ops::Pow;
use std::collections::BTreeMap;

fn power(x: &Q, n: i8) -> Q {
    if n == 0 {
        Q::from(1)
    } else {
        x.clone().pow(i32::from(n))
    }
}
fn evaluate_outer_form(p: &Polynomial, point: &[Q; 5]) -> Q {
    p.iter()
        .map(|(k, c): (&Key, &Q)| {
            point
                .iter()
                .enumerate()
                .fold(c.clone(), |v, (i, x)| v * power(x, k[i]))
        })
        .sum()
}
pub struct Test {
    pub d: Q,
    pub outer: [Q; 5],
    k: [Q; 4],
    offset: [Q; 4],
    gram: [[Q; 4]; 4],
    cache: BTreeMap<Directions, Vec<Vec<Q>>>,
    powers: BTreeMap<Outer, Q>,
}
impl Test {
    pub fn new(d: Q, outer: [Q; 5], chart: &Chart) -> Self {
        let k = chart
            .longitudinal
            .each_ref()
            .map(|q| evaluate_outer_form(q, &outer));
        Self {
            d,
            outer,
            k,
            offset: chart.offset.clone(),
            gram: chart.gram.clone(),
            cache: [([0; 4], vec![vec![Q::from(1)]])].into(),
            powers: BTreeMap::new(),
        }
    }
    // q is shifted by -x*k in the combined pair of denominators. This expansion pairs vectors using
    // the full external Gram matrix. It uses neither the k-transverse projector nor A/B division.
    fn moment_polynomial(&mut self, ns: Directions) -> Vec<Vec<Q>> {
        if let Some(p) = self.cache.get(&ns) {
            return p.clone();
        }
        let n = usize::from(ns.iter().sum::<u8>());
        let i = ns.iter().position(|&v| v != 0).unwrap();
        let mut left = ns;
        left[i] -= 1;
        let old = self.moment_polynomial(left);
        let mut out = (0..=n / 2)
            .map(|m| vec![Q::new(); n - 2 * m + 1])
            .collect::<Vec<_>>();
        for (m, group) in old.iter().enumerate() {
            for (t, c) in group.iter().enumerate() {
                out[m][t] -= c.clone() * &self.offset[i];
                out[m][t + 1] -= c.clone() * &self.k[i];
            }
        }
        for j in 0..4 {
            if left[j] == 0 {
                continue;
            }
            let mut pair = left;
            pair[j] -= 1;
            let old = self.moment_polynomial(pair);
            let factor = self.gram[i][j].clone() * left[j];
            for (m, group) in old.iter().enumerate() {
                for (t, c) in group.iter().enumerate() {
                    out[m + 1][t] += c.clone() * &factor;
                }
            }
        }
        self.cache.insert(ns, out.clone());
        out
    }
    pub fn expected(&mut self, ns: Directions, indices: [i8; 2]) -> Q {
        let [a, b] = indices;
        let n = a + b;
        let half: Q = self.d.clone() / 2;
        let alpha: Q = half.clone() - i32::from(a);
        let beta: Q = half.clone() - i32::from(b);
        let alpha_beta = alpha.clone() + &beta;
        let rising =
            |x: &Q, k: usize| (0..k).fold(Q::from(1), |acc, j| acc * (x.clone() + j as u32));
        let levels = self.moment_polynomial(ns);
        let mut result = Q::new();
        let mut gaussian = Q::from(1);
        for (m, terms) in levels.iter().enumerate() {
            if m != 0 {
                gaussian *= self.outer[0].clone() * 2;
                gaussian /= Q::from(i32::from(n) - m as i32) - &half;
            }
            for (t, c) in terms.iter().enumerate() {
                let beta_integral =
                    rising(&alpha, m + t) * rising(&beta, m) / rising(&alpha_beta, 2 * m + t);
                result += c.clone() * &gaussian * beta_integral;
            }
        }
        // Raise the scalar bubble powers through Gamma(z+1)=z Gamma(z), independent of the
        // explicit integer polynomials in the transverse-projection implementation.
        let mut actual = [1i8, 1i8];
        for side in 0..2 {
            while actual[side] < indices[side] {
                let n = Q::from(actual[0] + actual[1]);
                let a = Q::from(actual[side]);
                result *= n.clone() - &half;
                result *= self.d.clone() - &n - 1;
                result /= a.clone() * (half.clone() - a - 1);
                result /= &self.outer[0];
                actual[side] += 1;
            }
        }
        result
    }
    pub fn actual(&mut self, row: &Expansion, rank: usize) -> Q {
        let mut weight = Q::new();
        for (k, coefs) in row {
            let m = self.powers.entry(*k).or_insert_with(|| {
                self.outer
                    .iter()
                    .enumerate()
                    .fold(Q::from(1), |a, (i, x)| a * power(x, 1 - k[i]))
            });
            let v = coefs.iter().rev().fold(Q::new(), |a, c| a * &self.d + c);
            weight += v * &*m;
        }
        for i in 0..rank / 2 {
            weight /= self.d.clone() + (2 * i as i32 - 1);
        }
        weight
    }
}
