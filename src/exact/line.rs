//! Numerators along a line in phase space, modulo one prime.
//!
//! Every invariant (s12, t13, t14, t23, t24, m_H²) is linear in t. The table
//! is evaluated at rational t in F_p(i) and each coefficient is reconstructed
//! as a rational function of t by Thiele interpolation, with held-out points
//! as the check. Frame square roots are taken independently at every t, so a
//! successful reconstruction also shows that the coefficients do not depend
//! on the branch of any square root, i.e. are rational in the invariants.
use super::{field::Ring, point::ExactPoint};
use rug::Rational;
use serde::Serialize;
use std::collections::BTreeMap;

/// The point (1−t)·a + t·b, invariant by invariant.
pub fn on_line(a: &ExactPoint, b: &ExactPoint, t: &Rational) -> ExactPoint {
    let mix = |x: &Rational, y: &Rational| {
        Rational::from(1 - t.clone()) * x.clone() + t.clone() * y.clone()
    };
    ExactPoint {
        name: format!("{}->{}@{}", a.name, b.name, t),
        invariants: std::array::from_fn(|i| mix(&a.invariants[i], &b.invariants[i])),
        higgs_mass_squared: mix(&a.higgs_mass_squared, &b.higgs_mass_squared),
        provenance: "line".into(),
    }
}

/// f(x) = a0 + (x−x0)/(a1 + (x−x1)/(a2 + …)).
#[derive(Clone)]
pub struct Thiele<E> {
    nodes: Vec<E>,
    coeffs: Vec<E>,
}

impl<E: Clone> Thiele<E> {
    pub fn new() -> Self {
        Self {
            nodes: Vec::new(),
            coeffs: Vec::new(),
        }
    }

    pub fn len(&self) -> usize {
        self.nodes.len()
    }

    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    pub fn push<R: Ring<E = E>>(&mut self, r: &R, x: &E, f: &E) -> Result<(), String> {
        let mut v = f.clone();
        for (xk, ak) in self.nodes.iter().zip(&self.coeffs) {
            let d = r.sub(&v, ak);
            v = r.mul(&r.sub(x, xk), &r.inv(&d).map_err(|_| "degenerate inverse difference")?);
        }
        self.nodes.push(x.clone());
        self.coeffs.push(v);
        Ok(())
    }

    pub fn eval<R: Ring<E = E>>(&self, r: &R, x: &E) -> Result<E, String> {
        let n = self.coeffs.len();
        if n == 0 {
            return Ok(r.zero());
        }
        let mut v = self.coeffs[n - 1].clone();
        for k in (0..n - 1).rev() {
            let q = r.mul(&r.sub(x, &self.nodes[k]), &r.inv(&v).map_err(|_| "pole")?);
            v = r.add(&self.coeffs[k], &q);
        }
        Ok(v)
    }

    /// Numerator and denominator degrees of the continued fraction.
    pub fn degrees<R: Ring<E = E>>(&self, r: &R) -> (usize, usize) {
        // Convergents P_k = a_k P_{k−1} + (x − x_{k−1}) P_{k−2}.
        let lin = |c: &E| vec![r.neg(c), r.one()];
        let mul = |a: &[E], b: &[E]| {
            let mut out = vec![r.zero(); a.len() + b.len() - 1];
            for (i, x) in a.iter().enumerate() {
                for (j, y) in b.iter().enumerate() {
                    out[i + j] = r.add(&out[i + j], &r.mul(x, y));
                }
            }
            out
        };
        let add = |a: Vec<E>, b: Vec<E>| {
            let n = a.len().max(b.len());
            (0..n)
                .map(|i| match (a.get(i), b.get(i)) {
                    (Some(x), Some(y)) => r.add(x, y),
                    (Some(x), None) | (None, Some(x)) => x.clone(),
                    _ => r.zero(),
                })
                .collect::<Vec<_>>()
        };
        let scale = |a: &[E], c: &E| a.iter().map(|x| r.mul(x, c)).collect::<Vec<_>>();
        let (mut p0, mut q0) = (vec![r.one()], vec![r.zero()]);
        let (mut p1, mut q1) = (vec![self.coeffs[0].clone()], vec![r.one()]);
        for k in 1..self.coeffs.len() {
            let l = lin(&self.nodes[k - 1]);
            let p2 = add(scale(&p1, &self.coeffs[k]), mul(&l, &p0));
            let q2 = add(scale(&q1, &self.coeffs[k]), mul(&l, &q0));
            (p0, q0, p1, q1) = (p1, q1, p2, q2);
        }
        let degree = |a: &[E]| a.iter().rposition(|x| !r.is_zero(x)).unwrap_or(0);
        (degree(&p1), degree(&q1))
    }
}

impl<E: Clone> Default for Thiele<E> {
    fn default() -> Self {
        Self::new()
    }
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct LineFit {
    /// Points used by the terminated continued fraction.
    pub points: usize,
    pub numerator_degree: usize,
    pub denominator_degree: usize,
}

/// Reconstruct every coefficient from values at nodes x_i. A coefficient is
/// accepted when its interpolant predicts `checks` consecutive further
/// points; None when the nodes run out first.
pub fn fit_line<R: Ring, K: Ord + Clone>(
    r: &R,
    xs: &[R::E],
    values: &[BTreeMap<K, R::E>],
    checks: usize,
) -> BTreeMap<K, Option<LineFit>> {
    let keys: std::collections::BTreeSet<K> =
        values.iter().flat_map(|m| m.keys().cloned()).collect();
    let mut out = BTreeMap::new();
    for key in keys {
        let mut th = Thiele::new();
        let mut hits = 0;
        let mut result = None;
        for (x, m) in xs.iter().zip(values) {
            let f = m.get(&key).cloned().unwrap_or_else(|| r.zero());
            if !th.is_empty() && th.eval(r, x).is_ok_and(|v| r.sub(&v, &f) == r.zero()) {
                hits += 1;
                if hits == checks {
                    let (n, d) = th.degrees(r);
                    result = Some(LineFit {
                        points: th.len(),
                        numerator_degree: n,
                        denominator_degree: d,
                    });
                    break;
                }
                continue;
            }
            hits = 0;
            if th.push(r, x, &f).is_err() {
                break;
            }
        }
        out.insert(key, result);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::field::{Fp2Ring, primes};

    #[test]
    fn thiele_recovers_a_rational_function() {
        let r = Fp2Ring::new(primes(1, 7)[0]).unwrap();
        // f(t) = (3t² − t + 5)/(t³ + 2t + 7)
        let f = |t: i64| {
            let num = r.int(3 * t * t - t + 5);
            let den = r.int(t * t * t + 2 * t + 7);
            r.mul(&num, &r.inv(&den).unwrap())
        };
        let xs: Vec<_> = (1..20).map(|t| r.int(t)).collect();
        let values: Vec<BTreeMap<u8, _>> = (1..20).map(|t| [(0u8, f(t))].into()).collect();
        let fit = fit_line(&r, &xs, &values, 2);
        let fit = fit[&0].as_ref().expect("terminates");
        assert_eq!((fit.numerator_degree, fit.denominator_degree), (2, 3));
        // A Thiele fraction with n nodes has degrees (⌈(n−1)/2⌉, ⌊(n−1)/2⌋),
        // so degrees (2, 3) need 2·3 + 1 nodes.
        assert_eq!(fit.points, 7);
    }
}
