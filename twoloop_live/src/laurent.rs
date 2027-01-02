//! Laurent coefficients in eps from values at several points.
use crate::common::{distance, modulus};
use crate::error::{Error, Result};
use rug::ops::Pow;
use rug::{Complex, Float, Rational};

/// Lowest power of eps.
pub const LOWEST: i32 = -4;
/// Number of orders that are given, `eps^-4` to `eps^0`.
pub const ORDERS: usize = 5;

/// The least squares fit of `eps^4 X` by a polynomial: a matrix from values to coefficients.
pub struct Fit {
    /// `rows[order][point]`, to be applied to `X`, for all orders of the fit.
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
        let rows = m.iter().map(|row| {
            let weights = row[unknowns..].iter().zip(eps);
            weights.map(|(w, e)| Float::with_val(bits, w * Rational::from(e.pow(4)))).collect()
        });
        Ok(Self { rows: rows.collect() })
    }

    /// The orders `eps^-4` to `eps^0`.
    pub fn apply(&self, values: &[Complex]) -> Vec<Complex> {
        self.rows[..ORDERS].iter().map(|row| product(row, values)).collect()
    }

    /// The orders above `eps^0` that the fit has.
    fn higher(&self, values: &[Complex]) -> Vec<Complex> {
        self.rows[ORDERS..].iter().map(|row| product(row, values)).collect()
    }

    /// What errors of the values can cause at most.
    pub fn errors(&self, errors: &[f64]) -> Vec<f64> {
        let row = |row: &Vec<Float>| row.iter().zip(errors).map(|(w, e)| w.to_f64().abs() * e).sum();
        self.rows[..ORDERS].iter().map(row).collect()
    }
}

fn product(row: &[Float], values: &[Complex]) -> Complex {
    let mut s = Complex::new(values[0].prec());
    for (w, x) in row.iter().zip(values) {
        s += Complex::with_val(x.prec(), x * w);
    }
    s
}

/// The fits of one set of values of eps: the one that is given and two that test it.
pub struct Fits {
    pub eps: Vec<Rational>,
    fits: [Fit; 3],
    /// What the first two missing orders, each with the coefficient one, add to the given orders:
    /// `leaks[order]`. Only for a fit with no order to spare.
    leaks: Option<Vec<[f64; 2]>>,
}

impl std::fmt::Debug for Fits {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Fits({:?})", self.eps)
    }
}

impl Fits {
    /// Up to 13 values determine `eps^-4` to `eps^3`; more leave orders to spare. The values of
    /// eps come in pairs of both signs, so even and odd orders do not see each other: one order
    /// less or more tests the one kind only, two orders the other one too.
    pub fn new(eps: Vec<Rational>, bits: u32) -> Result<Self> {
        let spare = eps.len() >= 14;
        let highest = if spare { [8, 9, 10] } else { [3, 2, 1] };
        let [a, b, c] = highest.map(|h| Fit::new(&eps, h, bits));
        let fits = [a?, b?, c?];
        let leaks = (!spare).then(|| {
            let missing = [1, 2].map(|k| {
                let power = |e: &Rational| Complex::with_val(bits, (Float::with_val(bits, Rational::from(e.pow(highest[0] + k))), 0));
                fits[0].apply(&eps.iter().map(power).collect::<Vec<_>>())
            });
            (0..ORDERS).map(|k| [0, 1].map(|m| modulus(&missing[m][k]))).collect()
        });
        Ok(Self { eps, fits, leaks })
    }

    pub fn apply(&self, values: &[Complex]) -> Vec<Complex> {
        self.fits[0].apply(values)
    }

    /// What errors of the values can cause at most.
    pub fn errors(&self, errors: &[f64]) -> Vec<f64> {
        let all = self.fits.each_ref().map(|fit| fit.errors(errors));
        (0..ORDERS).map(|k| all.iter().map(|e| e[k]).fold(0.0, f64::max)).collect()
    }

    /// Largest difference of the given orders to the other two fits.
    pub fn differences(&self, values: &[Complex]) -> Vec<f64> {
        let given = self.apply(values);
        let tests = [1, 2].map(|i| self.fits[i].apply(values));
        (0..ORDERS).map(|k| tests.iter().map(|test| distance(&given[k], &test[k])).fold(0.0, f64::max)).collect()
    }

    /// An estimate, no bound, of what the orders that are not in the fit change in the given ones.
    ///
    /// With orders to spare the other fits tell it. With eight values the fit takes all there is,
    /// and the missing orders `eps^4` and `eps^5` follow from the two highest that it has and from
    /// their growth over the two before them. What they add to the given orders is then exact: for
    /// `eps = +-h ... +-4h` it is `273 h^4` times the coefficient of `eps^4` at `eps^0`. Pairs are
    /// compared, since one coefficient alone can be small by accident.
    ///
    /// For complete sums this is a good measure, see `INTERFACE.md`; what cancels between charts
    /// cancels here too.
    pub fn cut(&self, values: &[Complex]) -> Vec<f64> {
        let Some(leaks) = &self.leaks else { return self.differences(values) };
        let low = modulus(&self.apply(values)[ORDERS - 1]);
        let [c1, c2, c3] = self.fits[0].higher(values).iter().map(modulus).collect::<Vec<_>>()[..] else { unreachable!("eps^1 to eps^3") };
        if c2 + c3 == 0.0 {
            return vec![0.0; ORDERS];
        }
        // No series that grows by more has a meaning at the largest eps.
        let largest = self.eps.iter().map(|e| e.to_f64().abs()).fold(0.0, f64::max);
        let growth = ((c2 + c3) / (low + c1)).min(1.0 / (largest * largest));
        let step = growth.max(1.0).sqrt();
        let next = [c2.max(c3 / step) * growth, c3.max(c2 * step) * growth];
        leaks.iter().map(|[a, b]| a * next[0] + b * next[1]).collect()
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

    /// Coefficients that grow by 20 in every order, once with every third one of half the size and
    /// the other sign. The estimate must hold within a factor of three on the small side.
    #[test]
    fn the_cut_of_eight_values_is_estimated() {
        let eps = eps()[..8].to_vec();
        let value = |e: &Rational, sign: f64| {
            (-4..40).fold(Float::new(400), |s, k| s + Float::with_val(400, e).pow(k) * 20f64.powi(k) * if k % 3 == 0 { sign } else { 1.0 })
        };
        let fits = Fits::new(eps.clone(), 400).unwrap();
        for sign in [1.0, -0.5] {
            let values = eps.iter().map(|e| Complex::with_val(400, (value(e, sign), 0))).collect::<Vec<_>>();
            let (found, cut) = (fits.apply(&values), fits.cut(&values));
            let old = fits.differences(&values);
            for k in 0..ORDERS {
                let order = k as i32 - 4;
                let true_error = Float::with_val(400, found[k].real() - 20f64.powi(order) * if order % 3 == 0 { sign } else { 1.0 });
                let ratio = cut[k] / true_error.to_f64().abs();
                assert!((1.0 / 3.0..5.0).contains(&ratio), "eps^{order}: {ratio}");
                assert!(old[k] > 100.0 * cut[k]);
            }
            // The factor at eps^0.
            let h = 1.0 / 2003f64;
            assert!((fits.leaks.as_ref().unwrap()[ORDERS - 1][0] / (273.0 * h.powi(4)) - 1.0).abs() < 1e-12);
        }
    }
}
