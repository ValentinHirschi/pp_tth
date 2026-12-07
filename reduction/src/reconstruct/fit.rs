//! Fit a homogeneous linear rational ansatz on independent multivariate points.
use super::polynomial::{Factor, Fraction, Polynomial, Powers, monomial, monomials, multiply, one};
use super::sampling::{Count, Degrees, Oracle, random_points, to_elements};
use rustred::algebra::reconstruct::{Lift, Zp, rational_image};
use serde_json::{Value, json};
use std::collections::BTreeMap;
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
        coordinate_bounds: Option<(&[usize], &[usize])>,
    ) -> Result<Self, String> {
        let num = monomials(
            dims,
            degrees.numerator,
            limit,
            coordinate_bounds.map(|v| v.0),
        )?;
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
        let den = monomials(dims, den_degree, limit, coordinate_bounds.map(|v| v.1))?;
        if num.len() + den.len() - 1 > limit {
            return Err(format!(
                "{} independent coefficients exceed configured dense-matrix limit {limit}",
                num.len() + den.len() - 1
            ));
        }
        Ok(Self { num, den, known })
    }

    pub(super) fn with_support(
        dims: usize,
        shape: &Degrees,
        factors: &[Factor],
        num: Vec<Powers>,
    ) -> Result<Self, String> {
        if shape.remaining_denominator != 0 || num.is_empty() {
            return Err("invalid cleared polynomial support".into());
        }
        let mut known = one(dims);
        for (f, &power) in factors.iter().zip(&shape.multiplicities) {
            for _ in 0..power {
                known = multiply(&known, &f.polynomial);
            }
        }
        Ok(Self {
            num,
            den: vec![vec![0; dims]],
            known,
        })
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
            let sign = field.neg(&values[output]);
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

/// With a known denominator, outputs sharing the same numerator support
/// share a Vandermonde matrix and use distinct right-hand sides.
fn fit_images(
    field: &Zp64,
    samples: &[(Vec<Zp>, Vec<Zp>)],
    bases: &[Basis],
) -> Result<Vec<(Vec<Zp>, usize)>, String> {
    let mut groups: BTreeMap<&Vec<Powers>, Vec<usize>> = BTreeMap::new();
    let mut results: Vec<Option<(Vec<Zp>, usize)>> = vec![None; bases.len()];
    for (i, basis) in bases.iter().enumerate() {
        if basis.den.len() == 1 {
            groups.entry(&basis.num).or_default().push(i);
        } else {
            results[i] = Some(basis.image(field, samples, i)?);
        }
    }
    for (powers, outputs) in groups {
        let n = powers.len();
        let width = n + outputs.len();
        let mut matrix = Vec::with_capacity(samples.len() * width);
        for (x, weighted_values) in samples {
            matrix.extend(powers.iter().map(|q| monomial(field, q, x)));
            matrix.extend(outputs.iter().map(|&i| weighted_values[i]));
        }
        let mut m = Matrix::from_linear(matrix, samples.len() as u32, width as u32, field.clone())?;
        let rank = m.row_reduce(n as u32);
        if rank != n {
            return Err(format!("rank {rank} for {n} shared numerator monomials"));
        }
        if m.row_iter()
            .skip(n)
            .any(|r| r[n..].iter().any(|v| !field.is_zero(v)))
        {
            return Err("inconsistent known-denominator polynomial on extra fit equations".into());
        }
        for (j, output) in outputs.into_iter().enumerate() {
            let mut coefficients: Vec<_> = m.row_iter().take(n).map(|row| row[n + j]).collect();
            coefficients.push(field.one());
            results[output] = Some((coefficients, 0));
        }
    }
    Ok(results.into_iter().map(Option::unwrap).collect())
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
    let mut pivots = vec![None; bases.len()];
    let mut kept_primes = vec![0usize; bases.len()];
    let mut used_primes = 0;
    let mut shared_keys = BTreeMap::new();
    let mut unique_factors = Vec::new();
    let mut which_factor = Vec::new();
    for basis in bases {
        let index = *shared_keys.entry(&basis.known).or_insert_with(|| {
            unique_factors.push(&basis.known);
            unique_factors.len() - 1
        });
        which_factor.push(index);
    }
    for (i, &prime) in primes.iter().enumerate() {
        let field = Zp64::new(prime);
        let mut count = Count::new(prime, seed.wrapping_add(i as u64));
        let phase = if used_primes == 0 { "fit" } else { "crt_lift" };
        let field_factors = unique_factors
            .iter()
            .map(|poly| {
                poly.iter()
                    .map(|(q, c)| Some((q, rational_image(c, &field)?)))
                    .collect::<Option<Vec<_>>>()
            })
            .collect::<Option<Vec<_>>>();
        let Some(field_factors) = field_factors else {
            diagnostics.push(json!({"phase":phase,"samples":count,"rejected_prime":"undefined coefficient in candidate denominator"}));
            continue;
        };
        let mut samples = Vec::with_capacity(target);
        let mut known_poles = 0;
        for raw in random_points(dims, (target * 4).max(target + 32), prime, count.seed) {
            if let Some(values) = count.sample(oracle, &raw, labels.len())? {
                let x = to_elements(&field, &raw);
                let known: Vec<_> = field_factors
                    .iter()
                    .map(|p| {
                        let mut v = field.zero();
                        for (q, c) in p {
                            field.add_mul_assign(&mut v, c, &monomial(&field, q, &x));
                        }
                        v
                    })
                    .collect();
                if known.iter().any(|v| field.is_zero(v)) {
                    known_poles += 1;
                    continue;
                }
                let weighted = to_elements(&field, &values)
                    .into_iter()
                    .zip(&which_factor)
                    .map(|(y, &j)| field.mul(&y, &known[j]))
                    .collect();
                samples.push((x, weighted));
                if samples.len() == target {
                    break;
                }
            }
        }
        let timer = Instant::now();
        let images = fit_images(&field, &samples, bases);
        let elapsed = timer.elapsed().as_secs_f64();
        let images = match images {
            Ok(v) => v,
            Err(reason) => {
                diagnostics.push(json!({"phase":phase,"samples":count,"matrix_seconds":elapsed,"additional_rows_at_known_poles":known_poles,"rejected_prime":reason}));
                continue;
            }
        };
        let lift_start = Instant::now();
        let mut restarted_outputs = Vec::new();
        let mut skipped_outputs = Vec::new();
        for (i, (group, (coefficients, pivot))) in lifts.iter_mut().zip(&images).enumerate() {
            if let Some(old) = pivots[i] {
                if *pivot > old {
                    skipped_outputs.push(labels[i]);
                    continue;
                }
                if *pivot < old {
                    group.fill(Lift::default());
                    kept_primes[i] = 0;
                    restarted_outputs.push(labels[i]);
                }
            }
            pivots[i] = Some(*pivot);
            kept_primes[i] += 1;
            for (lift, coefficient) in group.iter_mut().zip(coefficients) {
                lift.add(&field, &[*coefficient], &[field.one()]);
            }
        }
        used_primes += 1;
        diagnostics.push(json!({"phase":phase,"samples":count,"matrix_seconds":elapsed,"additional_rows_at_known_poles":known_poles,"lift_seconds":lift_start.elapsed().as_secs_f64(),"outputs_skipped_for_later_pivot":skipped_outputs,"outputs_restarted_for_earlier_pivot":restarted_outputs}));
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
                "per_output_kept_primes":kept_primes,"prime_runs":diagnostics,"training_wall_seconds":start.elapsed().as_secs_f64()});
            return Ok((exact, summary));
        }
    }
    Err(format!(
        "no stable rational lift within {} training primes: {}",
        primes.len(),
        json!(diagnostics)
    ))
}
