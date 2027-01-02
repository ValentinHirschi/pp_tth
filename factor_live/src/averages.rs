//! Averages of products of a loop momentum with external ones over its directions, as sums of
//! integrals with raised powers in higher dimensions.
use crate::evaluate::{Externals, FastMap};
use crate::fam::excess;
use crate::fp::{R, Z};
use crate::package::Line;

/// A monomial in `2 k.p_j`, 4 bits for every power.
pub(crate) fn key(powers: &[u8; 4]) -> usize {
    (0..4).map(|i| (powers[i] as usize) << (4 * i)).sum()
}

/// All monomials of four variables up to a degree, lower ones first.
fn monomials(degree: usize) -> Vec<[u8; 4]> {
    excess(4, degree).into_iter().map(|v| std::array::from_fn(|i| v[i])).collect()
}

/// An integral that contributes to an average: powers of the Feynman parameters, number of
/// contracted pairs, coefficient.
pub(crate) type Term = ([u8; 4], u8, R);

/// The averages of all monomials up to `degree`. The first line of a host has no shift and no
/// Feynman parameter here.
pub(crate) fn averages(
    external: &Externals,
    lines: &[Line],
    degree: usize,
    host: bool,
) -> Vec<([u8; 4], Vec<Term>)> {
    let mean = lines.iter().map(|line| -> [R; 4] {
        std::array::from_fn(|j| {
            let sum = (0..4).fold(Z, |s, a| s + external.products[a][j] * R::i(line.1[a]));
            -sum
        })
    });
    let mean: Vec<[R; 4]> = mean.collect();
    let mut places: FastMap<u64, usize> = FastMap::default();
    let mut out: Vec<([u8; 4], Vec<Term>)> = vec![];
    for monomial in monomials(degree) {
        let mut sum: FastMap<u64, R> = FastMap::default();
        let packed = |powers: &[u8; 4], pairs: u8| key(powers) as u64 | (pairs as u64) << 16;
        if let Some(j) = (0..4).find(|&j| monomial[j] > 0) {
            let mut rest = monomial;
            rest[j] -= 1;
            for (powers, pairs, x) in &out[places[&(key(&rest) as u64)]].1 {
                for (i, mean) in mean.iter().enumerate() {
                    if !mean[j].is0() {
                        let slot = i - host as usize;
                        *sum.entry(packed(powers, *pairs) + (1 << (4 * slot))).or_insert(Z) += *x * mean[j];
                    }
                }
            }
            for other in 0..4 {
                if rest[other] == 0 || external.products[j][other].is0() {
                    continue;
                }
                let mut less = rest;
                less[other] -= 1;
                let factor = -(external.products[j][other] * R::i(rest[other] as i64));
                for (powers, pairs, x) in &out[places[&(key(&less) as u64)]].1 {
                    *sum.entry(packed(powers, pairs + 1)).or_insert(Z) += *x * factor;
                }
            }
        } else {
            sum.insert(0, R::i(1));
        }
        places.insert(key(&monomial) as u64, out.len());
        let terms = sum.into_iter().filter(|x| !x.1.is0()).map(|(k, x)| {
            (std::array::from_fn(|i| (k >> (4 * i) & 15) as u8), (k >> 16) as u8, x)
        });
        out.push((monomial, terms.collect()));
    }
    out
}

/// Average of a product of `2 l.p_j` under the integral of the inserted bubble: monomial in
/// `2 k.p_j`, pairs, coefficient without the Gamma functions.
pub(crate) fn bubble(external: &Externals, powers: &[u8; 4], sign: i64) -> Vec<(u64, u8, R)> {
    let Some(j) = (0..4).find(|&j| powers[j] > 0) else {
        return vec![(0, 0, R::i(1))];
    };
    let mut rest = *powers;
    rest[j] -= 1;
    let single = bubble(external, &rest, sign);
    let mut out: Vec<_> =
        single.into_iter().map(|(m, pairs, f)| (m + (1 << (4 * j)), pairs, f * R::i(-sign))).collect();
    for other in 0..4 {
        if rest[other] == 0 || external.products[j][other].is0() {
            continue;
        }
        let mut less = rest;
        less[other] -= 1;
        let factor = -(external.products[j][other] * R::i(rest[other] as i64));
        out.extend(bubble(external, &less, sign).into_iter().map(|(m, pairs, f)| (m, pairs + 1, f * factor)));
    }
    out
}
