//! Laurent coefficients in eps from values at several points.
use crate::error::{Error, Result};
use rug::ops::Pow;
use rug::{Complex, Float, Rational};

/// Lowest power of eps.
pub const LOWEST: i32 = -4;
/// Number of orders that are given, `eps^-4` to `eps^0`.
pub const ORDERS: usize = 5;

/// The least squares fit of `eps^4 X` by a polynomial: a matrix from values to coefficients.
pub struct Fit {
    /// `rows[order][point]`, to be applied to `X`, for the orders that are given.
    rows: Vec<Vec<Float>>,
}

impl Fit {
    /// A fit with the powers `eps^-4 ... eps^highest`.
    pub fn new(eps: &[Rational], highest: i32, bits: u32) -> Result<Self> {
        let unknowns = (highest - LOWEST + 1) as usize;
        if eps.len() < unknowns || unknowns < ORDERS {
            return Err(Error::Data("too few values of eps for the fit".into()));
        }
        let powers = eps.iter().map(|e| {
            let mut v = vec![Rational::from(1)];
            for k in 1..unknowns {
                v.push(Rational::from(&v[k - 1] * e));
            }
            v
        });
        let powers = powers.collect::<Vec<_>>();
        let mut m = (0..unknowns).map(|i| {
            let normal = |j: usize| {
                powers.iter().fold(Rational::new(), |s, v| s + Rational::from(&v[i] * &v[j]))
            };
            let mut row = (0..unknowns).map(normal).collect::<Vec<_>>();
            row.extend(powers.iter().map(|v| v[i].clone()));
            row
        });
        let mut m = m.by_ref().collect::<Vec<_>>();
        for i in 0..unknowns {
            let pivot = (i..unknowns).find(|&r| m[r][i] != 0);
            let pivot = pivot.ok_or_else(|| Error::Data("two values of eps are equal".into()))?;
            m.swap(i, pivot);
            let factor = m[i][i].clone().recip();
            for x in &mut m[i] {
                *x *= &factor;
            }
            let row = m[i].clone();
            for (r, other) in m.iter_mut().enumerate() {
                if r != i && other[i] != 0 {
                    let factor = other[i].clone();
                    for (x, y) in other.iter_mut().zip(&row) {
                        *x -= Rational::from(&factor * y);
                    }
                }
            }
        }
        let rows = m[..ORDERS].iter().map(|row| {
            let weights = row[unknowns..].iter().zip(eps);
            weights.map(|(w, e)| Float::with_val(bits, w * Rational::from(e.pow(4)))).collect()
        });
        Ok(Self { rows: rows.collect() })
    }

    pub fn apply(&self, values: &[Complex]) -> Vec<Complex> {
        let row = |row: &Vec<Float>| {
            let mut s = Complex::new(values[0].prec());
            for (w, x) in row.iter().zip(values) {
                s += Complex::with_val(x.prec(), x * w);
            }
            s
        };
        self.rows.iter().map(row).collect()
    }

    /// What errors of the values can cause at most.
    pub fn errors(&self, errors: &[f64]) -> Vec<f64> {
        let row = |row: &Vec<Float>| row.iter().zip(errors).map(|(w, e)| w.to_f64().abs() * e).sum();
        self.rows.iter().map(row).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn eps() -> Vec<Rational> {
        let set = |n: i32| (1..=4).flat_map(move |k| [Rational::from((k, n)), Rational::from((-k, n))]);
        set(2003).chain(set(3001)).collect()
    }

    /// `sum c_k eps^k` at all points.
    fn series(terms: &[(i32, f64)]) -> Vec<Complex> {
        let value = |e: &Rational| {
            terms.iter().fold(Float::new(400), |s, (k, c)| s + Float::with_val(400, e).pow(*k) * *c)
        };
        eps().iter().map(|e| Complex::with_val(400, (value(e), 0))).collect()
    }

    #[test]
    fn coefficients_come_back() {
        let values = series(&[(-4, 3.0), (-3, -2.0), (-1, 7.0), (0, 5.0), (3, 1e4)]);
        let found = Fit::new(&eps(), 8, 400).unwrap().apply(&values);
        for (x, y) in found.iter().zip([3.0, -2.0, 0.0, 7.0, 5.0]) {
            assert!((x.real().to_f64() - y).abs() < 1e-25);
        }
    }

    /// An even order that is not in the fit: the fit with one odd order more does not see it.
    #[test]
    fn a_missing_even_order_is_seen_by_the_third_fit_only() {
        let values = series(&[(10, 1e30)]);
        let finite = |h| Fit::new(&eps(), h, 400).unwrap().apply(&values)[4].real().to_f64();
        assert!((finite(8) - finite(9)).abs() < 1e-9 * finite(8).abs());
        assert!(finite(8).abs() > 1.0);
        assert!((finite(8) - finite(10)).abs() > 0.99 * finite(8).abs());
    }
}
