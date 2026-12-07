//! Fit a homogeneous linear rational ansatz on independent multivariate points.
use super::polynomial::{
    Factor, Fraction, Polynomial, Powers, evaluate, monomial, monomials, multiply, one,
};
use super::sampling::{Count, Degrees, Oracle, random_points, to_elements};
use rustred::algebra::reconstruct::{Lift, Zp};
use serde_json::{Value, json};
use std::time::Instant;
use symbolica::domains::RingOps;
use symbolica::domains::finite_field::Zp64;
use symbolica::domains::rational::Rational;
use symbolica::prelude::Ring;
use symbolica::tensors::matrix::Matrix;

pub(super) struct Basis {
    num: Vec<Powers>,
    den: Vec<Powers>,
    known: Polynomial,
}

impl Basis {
    pub(super) fn from_degrees(
        dims: usize,
        degrees: &Degrees,
        factors: &[Factor],
        guided: bool,
        limit: usize,
    ) -> Result<Self, String> {
        let num = monomials(dims, degrees.numerator, limit)?;
        let mut known = one(dims);
        if guided {
            for (factor, &multiplicity) in factors.iter().zip(&degrees.multiplicities) {
                for _ in 0..multiplicity {
                    known = multiply(&known, &factor.polynomial);
                }
            }
        }
        let den_degree = if guided {
            degrees.remaining_denominator
        } else {
            degrees.denominator
        };
        let den = monomials(dims, den_degree, limit)?;
        if num.len() + den.len() - 1 > limit {
            return Err(format!(
                "{} independent coefficients exceed configured dense-matrix limit {limit}",
                num.len() + den.len() - 1
            ));
        }
        Ok(Self { num, den, known })
    }

    fn width(&self) -> usize {
        self.num.len() + self.den.len()
    }

    fn image(
        &self,
        field: &Zp64,
        samples: &[(Vec<Zp>, Vec<Zp>)],
        output: usize,
    ) -> Result<(Vec<Zp>, usize), String> {
        let n = self.width();
        let mut rows = Vec::with_capacity(samples.len() * n);
        for (point, values) in samples {
            let f =
                evaluate(&self.known, field, point).ok_or("candidate undefined in prime field")?;
            if field.is_zero(&f) {
                continue;
            }
            let sign = field.neg(&field.mul(&values[output], &f));
            rows.extend(self.num.iter().map(|powers| monomial(field, powers, point)));
            rows.extend(
                self.den
                    .iter()
                    .map(|powers| field.mul(&sign, &monomial(field, powers, point))),
            );
        }
        let nrows = (rows.len() / n) as u32;
        let mut system = Matrix::from_linear(rows, nrows, n as u32, field.clone())?;
        let rank = system.row_reduce(n as u32);
        if rank != n - 1 {
            return Err(format!(
                "output {output}, expected nullity one, got {} for {n} columns",
                n - rank
            ));
        }
        let mut pivot = Vec::with_capacity(rank);
        for row in system.row_iter().take(rank) {
            pivot.push(
                row.iter()
                    .position(|x| !field.is_zero(x))
                    .ok_or("empty pivot row")?,
            );
        }
        let free = (0..n)
            .find(|i| !pivot.contains(i))
            .ok_or("trivial kernel")?;
        let mut vector = vec![field.zero(); n];
        vector[free] = field.one();
        for (row, column) in system.row_iter().zip(pivot) {
            vector[column] = field.neg(&row[free]);
        }
        let first = vector[self.num.len()..]
            .iter()
            .position(|x| !field.is_zero(x))
            .ok_or("identically zero denominator")?;
        let scale = field
            .try_inv(&vector[self.num.len() + first])
            .ok_or("bad normalization")?;
        for v in &mut vector {
            *v = field.mul(&*v, &scale);
        }
        Ok((vector, first))
    }

    fn exact(&self, lifted: &[Lift]) -> Option<Fraction> {
        let values: Vec<Rational> = lifted
            .iter()
            .map(|lift| {
                let ratio = lift.result()?;
                Some(&ratio.numerator[0] / &ratio.denominator[0])
            })
            .collect::<Option<_>>()?;
        let num = self
            .num
            .iter()
            .cloned()
            .zip(values.iter().cloned())
            .collect();
        let residual = self
            .den
            .iter()
            .cloned()
            .zip(values[self.num.len()..].iter().cloned())
            .collect();
        let mut fraction = Fraction {
            numerator: num,
            denominator: multiply(&self.known, &residual),
        };
        fraction.normalize().ok()?;
        Some(fraction)
    }
}

pub(super) fn train(
    oracle: &Oracle<'_>,
    dims: usize,
    labels: &[&str],
    bases: &[Basis],
    primes: &[u64],
    seed: u64,
) -> Result<(Vec<Fraction>, Value), String> {
    let start = Instant::now();
    let required = bases
        .iter()
        .map(|b| b.width() - 1)
        .max()
        .ok_or("empty output list")?;
    // One extra independent equation detects inconsistent degree/support guesses, even at the first prime.
    let target = required + 1;
    let mut diagnostics = Vec::new();
    let mut lifts: Vec<_> = bases
        .iter()
        .map(|b| vec![Lift::default(); b.width()])
        .collect();
    let mut pivots: Option<Vec<usize>> = None;
    let mut used_primes = 0;
    for (i, &prime) in primes.iter().enumerate() {
        let field = Zp64::new(prime);
        let mut count = Count::new(prime, seed.wrapping_add(i as u64));
        let mut samples = Vec::with_capacity(target);
        for raw in random_points(dims, target + 16, prime, count.seed) {
            if let Some(values) = count.sample(oracle, &raw, labels.len())? {
                samples.push((to_elements(&field, &raw), to_elements(&field, &values)));
                if samples.len() == target {
                    break;
                }
            }
        }
        let timer = Instant::now();
        let images: Result<Vec<_>, _> = bases
            .iter()
            .enumerate()
            .map(|(output, basis)| basis.image(&field, &samples, output))
            .collect();
        let elapsed = timer.elapsed().as_secs_f64();
        let phase = if used_primes == 0 { "fit" } else { "crt_lift" };
        let images = match images {
            Ok(v) => v,
            Err(reason) => {
                diagnostics.push(json!({"phase":phase,"samples":count,"matrix_seconds":elapsed,"rejected_prime":reason}));
                continue;
            }
        };
        let current: Vec<_> = images.iter().map(|(_, pivot)| *pivot).collect();
        if let Some(previous) = &pivots {
            // An unusually late pivot can only arise by cancellation modulo this prime.
            if current != *previous {
                if current.iter().zip(previous).all(|(c, p)| c <= p) {
                    for output in &mut lifts {
                        output.fill(Lift::default());
                    }
                    used_primes = 0;
                } else {
                    diagnostics.push(json!({"phase":phase,"samples":count,"matrix_seconds":elapsed,"rejected_prime":"later denominator pivot"}));
                    continue;
                }
            }
        }
        pivots = Some(current);
        let lift_start = Instant::now();
        for (group, (coefficients, _)) in lifts.iter_mut().zip(&images) {
            for (lift, coefficient) in group.iter_mut().zip(coefficients) {
                lift.add(&field, &[*coefficient], &[field.one()]);
            }
        }
        used_primes += 1;
        diagnostics.push(json!({"phase":phase,"samples":count,"matrix_seconds":elapsed,"lift_seconds":lift_start.elapsed().as_secs_f64()}));
        let exact = bases
            .iter()
            .zip(&lifts)
            .map(|(b, l)| b.exact(l))
            .collect::<Option<Vec<_>>>();
        if let Some(exact) = exact {
            let sizes: Vec<_> = labels.iter().zip(bases).zip(&exact).map(|((label,b),fraction)|json!({
                "label":label,"numerator_monomials":b.num.len(),"residual_denominator_monomials":b.den.len(),
                "independent_unknowns":b.width()-1,"fitted_numerator_terms":fraction.numerator.len(),
                "fitted_denominator_terms":fraction.denominator.len()
            })).collect();
            let summary = json!({"outputs":sizes,"samples_per_fit_prime_target":target,"accepted_primes_for_stable_lift":used_primes,
                "prime_runs":diagnostics,"training_wall_seconds":start.elapsed().as_secs_f64()});
            return Ok((exact, summary));
        }
    }
    Err(format!(
        "no stable rational lift within {} training primes: {}",
        primes.len(),
        json!(diagnostics)
    ))
}
