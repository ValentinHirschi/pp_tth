use super::polynomial::{Factor, on_line};
use rustred::algebra::reconstruct::{Interpolator, Zp, poly, probe_points};
use serde::Serialize;
use std::time::Instant;
use symbolica::domains::RingOps;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};

pub(super) type Oracle<'a> = dyn Fn(u64, &[u64]) -> Result<Vec<u64>, String> + 'a;

#[derive(Debug, Serialize)]
pub(super) struct Count {
    pub prime: u64,
    pub seed: u64,
    pub attempted: usize,
    pub accepted: usize,
    pub rejected: usize,
    pub oracle_seconds: f64,
    pub first_rejection: Option<String>,
    pub unusable_profile: Option<String>,
}

impl Count {
    pub fn new(prime: u64, seed: u64) -> Self {
        Self {
            prime,
            seed,
            attempted: 0,
            accepted: 0,
            rejected: 0,
            oracle_seconds: 0.0,
            first_rejection: None,
            unusable_profile: None,
        }
    }

    pub fn sample(
        &mut self,
        oracle: &Oracle<'_>,
        point: &[u64],
        outputs: usize,
    ) -> Result<Option<Vec<u64>>, String> {
        let start = Instant::now();
        let values = oracle(self.prime, point);
        self.oracle_seconds += start.elapsed().as_secs_f64();
        self.attempted += 1;
        match values {
            Ok(values) if values.len() == outputs && values.iter().all(|v| *v < self.prime) => {
                self.accepted += 1;
                Ok(Some(values))
            }
            Ok(_) => Err("oracle returned wrong output count or a noncanonical residue".into()),
            Err(reason) => {
                self.rejected += 1;
                self.first_rejection.get_or_insert(reason);
                Ok(None)
            }
        }
    }
}

/// Sample each coordinate from an independent deterministic RustRed point stream.
pub(super) fn random_points(dim: usize, count: usize, prime: u64, seed: u64) -> Vec<Vec<u64>> {
    let streams: Vec<_> = (0..dim)
        .map(|i| {
            let stream = seed.wrapping_add(0x9e3779b97f4a7c15u64.wrapping_mul(i as u64));
            probe_points(stream, prime, count)
        })
        .collect();
    (0..count)
        .map(|row| streams.iter().map(|axis| axis[row]).collect())
        .collect()
}

pub(super) fn to_elements(field: &Zp64, raw: &[u64]) -> Vec<Zp> {
    raw.iter().map(|v| field.to_element(*v)).collect()
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub(super) struct Degrees {
    pub numerator: usize,
    pub denominator: usize,
    /// In the same order as the hypothesis list. Any unrecognised factor stays in the fit.
    pub multiplicities: Vec<usize>,
    pub remaining_denominator: usize,
}

/// Learn the minimal degrees and test candidate factors on a generic affine line.
/// The candidate factors are compared with an interpolated denominator, not with
/// an analytic answer for the reduction coefficient.
fn slice(
    oracle: &Oracle<'_>,
    variables: usize,
    outputs: usize,
    factors: &[Factor],
    count: &mut Count,
) -> Result<Vec<Degrees>, String> {
    let field = Zp64::new(count.prime);
    let line = random_points(variables, 2, count.prime, count.seed);
    let offset = to_elements(&field, &line[0]);
    let slope = to_elements(&field, &line[1]);
    let factor_curves: Vec<_> = factors
        .iter()
        .map(|f| {
            let curve =
                on_line(&f.polynomial, &field, &offset, &slope).ok_or("candidate has bad prime")?;
            if curve.len() == 1 {
                return Err(format!("constant slice of candidate {}", f.name));
            }
            Ok(curve)
        })
        .collect::<Result<_, String>>()?;
    for (i, curve) in factor_curves.iter().enumerate() {
        let expected = factors[i]
            .polynomial
            .keys()
            .map(|m| m.iter().sum::<usize>())
            .max()
            .unwrap_or(0);
        if curve.len() != expected + 1 {
            return Err(format!(
                "degree loss for candidate {} on this line",
                factors[i].name
            ));
        }
        for (j, other) in factor_curves.iter().enumerate().take(i) {
            if poly::gcd(&field, curve, other).len() > 1 {
                return Err(format!(
                    "candidate images {} and {} share a root on this line",
                    factors[i].name, factors[j].name
                ));
            }
        }
    }
    let mut interpolators = vec![Interpolator::new(3); outputs];
    let parameters = probe_points(count.seed ^ 0x456a39d341be, count.prime, 192);
    for t in parameters {
        let t = field.to_element(t);
        let point: Vec<_> = offset
            .iter()
            .zip(&slope)
            .map(|(a, b)| field.from_element(&field.add(a, &field.mul(b, &t))))
            .collect();
        let Some(values) = count.sample(oracle, &point, outputs)? else {
            continue;
        };
        for (interpolator, value) in interpolators.iter_mut().zip(values) {
            interpolator.feed(&field, &t, &field.to_element(value));
        }
        if interpolators.iter().all(Interpolator::done) {
            return interpolators
                .into_iter()
                .map(|interpolator| {
                    let (num, mut den) = interpolator
                        .rational(&field)
                        .ok_or("degenerate slice interpolation")?;
                    let denominator = den.len() - 1;
                    let mut multiplicities = vec![0; factors.len()];
                    for (power, curve) in multiplicities.iter_mut().zip(&factor_curves) {
                        while den.len() >= curve.len() {
                            let (quotient, remainder) = poly::div_rem(&field, &den, curve);
                            if !poly::is_zero(&field, &remainder) {
                                break;
                            }
                            den = quotient;
                            *power += 1;
                        }
                    }
                    Ok(Degrees {
                        numerator: num.len() - 1,
                        denominator,
                        multiplicities,
                        remaining_denominator: den.len() - 1,
                    })
                })
                .collect();
        }
    }
    Err(format!(
        "slice budget exhausted, accepted {}/{} probes",
        count.accepted, count.attempted
    ))
}

pub(super) fn discover(
    oracle: &Oracle<'_>,
    variables: usize,
    outputs: usize,
    factors: &[Factor],
    primes: &[u64],
    seed: u64,
) -> Result<(Vec<Degrees>, Vec<Count>), String> {
    let mut counts = Vec::new();
    let mut candidates = Vec::new();
    let mut last_error = None;
    for (i, &p) in primes.iter().enumerate() {
        let mut count = Count::new(p, seed.wrapping_add(i as u64));
        let result = slice(oracle, variables, outputs, factors, &mut count);
        if let Err(err) = &result {
            count.unusable_profile = Some(err.clone());
        }
        counts.push(count);
        match result {
            Ok(shape) if candidates.contains(&shape) => return Ok((shape, counts)),
            Ok(shape) => candidates.push(shape),
            Err(error) => last_error = Some(error),
        }
    }
    Err(format!(
        "degrees and denominator factors failed to agree on two distinct primes/lines: {last_error:?}"
    ))
}

/// Bound each numerator/residual denominator degree in a single coordinate,
/// holding the other coordinates at independent generic field values. Two
/// backgrounds on different unused primes must reproduce the complete shape.
pub(super) fn discover_axes(
    oracle: &Oracle<'_>,
    dims: usize,
    shapes: &[Degrees],
    factors: &[Factor],
    primes: &[u64],
) -> Result<(Vec<Vec<usize>>, Vec<Vec<usize>>, Vec<serde_json::Value>), String> {
    let mut observations = Vec::new();
    let mut diagnostics = Vec::new();
    for (run, &p) in primes.iter().enumerate() {
        let f = Zp64::new(p);
        let mut num = vec![vec![0; dims]; shapes.len()];
        let mut den = num.clone();
        let mut ok = true;
        for axis in 0..dims {
            let seed = 0xf810c4e5092bu64.wrapping_add((run * dims + axis) as u64);
            let mut count = Count::new(p, seed);
            let mut point = random_points(dims, 1, p, seed).pop().unwrap();
            let mut curves = vec![Interpolator::new(3); shapes.len()];
            for t in probe_points(seed ^ 0xdab6f5532c, p, 192) {
                point[axis] = t;
                if let Some(values) = count.sample(oracle, &point, shapes.len())? {
                    for (curve, y) in curves.iter_mut().zip(values) {
                        curve.feed(&f, &f.to_element(t), &f.to_element(y));
                    }
                    if curves.iter().all(Interpolator::done) {
                        break;
                    }
                }
            }
            for (j, (curve, shape)) in curves.iter().zip(shapes).enumerate() {
                let Some((n, d)) = curve.rational(&f).filter(|_| curve.done()) else {
                    ok = false;
                    break;
                };
                let known_degree: usize = factors
                    .iter()
                    .zip(&shape.multiplicities)
                    .map(|(factor, power)| {
                        power * factor.polynomial.keys().map(|k| k[axis]).max().unwrap_or(0)
                    })
                    .sum();
                let Some(residual) = (d.len() - 1).checked_sub(known_degree) else {
                    ok = false;
                    break;
                };
                num[j][axis] = n.len() - 1;
                den[j][axis] = residual;
            }
            diagnostics.push(serde_json::json!({"axis":axis,"samples":count,"profile_valid":ok}));
            if !ok {
                break;
            }
        }
        if ok {
            if observations.iter().any(|(n, d)| n == &num && d == &den) {
                return Ok((num, den, diagnostics));
            }
            observations.push((num, den));
        }
    }
    Err(format!(
        "could not confirm individual-variable degree bounds: {}",
        serde_json::json!(diagnostics)
    ))
}
