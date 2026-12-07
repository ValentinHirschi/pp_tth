//! Rational maps of multiscale IBP coefficients from prime-field numerical reductions.
mod fit;
mod polynomial;
mod sampling;
use fit::{Basis, train};
pub use polynomial::Factor;
use polynomial::Fraction;
use rustred::algebra::reconstruct::reconstruction_primes;
use sampling::{Count, Oracle, discover, random_points, to_elements};
use serde_json::{Value, json};
use std::collections::HashSet;
use std::time::Instant;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};

/// Both fits start with identical slice-degree information. The second fit also
/// knows the candidate factors that divide the reconstructed slice denominators.
pub fn compare(
    variables: &[&str],
    labels: &[&str],
    factors: &[Factor],
    oracle: impl Fn(u64, &[u64]) -> Result<Vec<u64>, String>,
) -> Result<(Value, Value), String> {
    let unique = |v: &[&str]| {
        !v.is_empty()
            && v.iter().all(|x| !x.is_empty())
            && v.iter().copied().collect::<HashSet<_>>().len() == v.len()
    };
    if !unique(variables) || !unique(labels) {
        return Err("variables and labels must be nonempty and unique".into());
    }
    let dims = variables.len();
    let mut names = HashSet::new();
    for f in factors {
        if !names.insert(&f.name)
            || f.polynomial.keys().any(|p| p.len() != dims)
            || !f.polynomial.keys().any(|p| p.iter().any(|i| *i > 0))
        {
            return Err(format!(
                "malformed or duplicate denominator factor {}",
                f.name
            ));
        }
    }
    let primes = reconstruction_primes(16);
    let discovery_start = Instant::now();
    let (degrees, slices) = discover(
        &oracle,
        dims,
        labels.len(),
        factors,
        &primes[..4],
        0x3dab8d7a7dec,
    )?;
    let discovery_wall = discovery_start.elapsed().as_secs_f64();
    let bases = |guided| {
        degrees
            .iter()
            .map(|d| Basis::from_degrees(dims, d, factors, guided, 1300))
            .collect::<Result<Vec<_>, _>>()
    };
    let (blind, blind_metrics) = match bases(false) {
        Ok(b) => {
            let (m, r) = train(&oracle, dims, labels, &b, &primes[4..12], 0xd90c3aa59)?;
            (Some(m), r)
        }
        Err(error) => (None, json!({"skipped":error})),
    };
    let (map, guided_metrics) = train(
        &oracle,
        dims,
        labels,
        &bases(true)?,
        &primes[4..12],
        0xd90c3aa59,
    )?;
    if blind.as_ref().is_some_and(|m| m != &map) {
        return Err("exact dense and denominator-guided maps disagree".into());
    }
    let verification_start = Instant::now();
    let validation = validate(&oracle, dims, labels, &map, &primes[12..], 0x8dce2f00b473)?;
    let validation_wall = verification_start.elapsed().as_secs_f64();
    let selected: Vec<_> = labels
        .iter()
        .zip(&degrees)
        .map(|(label, d)| json!({"label":label,"shape":d}))
        .collect();
    let coefficients: Vec<_> = labels
        .iter()
        .zip(&map)
        .map(|(name, fraction)| fraction.json(name, dims))
        .collect();
    let hypotheses: Vec<_> = factors.iter().map(|f| &f.name).collect();
    Ok((
        json!({"schema":"pp-tth-rational-map-v1","variables":variables,"coefficients":coefficients}),
        json!({"schema":"pp-tth-reconstruction-benchmark-v1","variables":variables,"denominator_hypotheses":hypotheses,"shapes":selected,
             "shared_discovery":{"prime_runs":slices,"wall_seconds":discovery_wall},
             "dense_total_degree":blind_metrics,"denominator_guided":guided_metrics,
             "exact_dense_guided_agreement":blind.is_some(),
             "shared_off_slice_validation":{"prime_runs":validation,"wall_seconds":validation_wall},
             "counting":"One accepted probe returns all output coefficients; prime_runs refer to actual calls. Dense and guided training use identical point streams for comparison. Discovery and final validation each run once for both methods."}),
    ))
}

fn validate(
    oracle: &Oracle<'_>,
    dims: usize,
    labels: &[&str],
    map: &[Fraction],
    primes: &[u64],
    seed: u64,
) -> Result<Vec<Value>, String> {
    let mut diagnostics = Vec::new();
    let mut successful = 0;
    for (i, &prime) in primes.iter().enumerate() {
        let field = Zp64::new(prime);
        let mut count = Count::new(prime, seed.wrapping_add(i as u64));
        let mut verified = 0;
        let mut undefined = 0;
        for point in random_points(dims, 24, prime, count.seed) {
            let Some(values) = count.sample(oracle, &point, labels.len())? else {
                continue;
            };
            let coord = to_elements(&field, &point);
            let Some(fitted) = map
                .iter()
                .map(|f| f.image(&field, &coord))
                .collect::<Option<Vec<_>>>()
            else {
                undefined += 1;
                continue;
            };
            for ((label, &actual), prediction) in labels.iter().zip(&values).zip(fitted) {
                let prediction = field.from_element(&prediction);
                if prediction != actual {
                    return Err(format!(
                        "held-out mismatch for {label} at p={prime}, point={point:?}: reconstructed {prediction}, oracle {actual}"
                    ));
                }
            }
            verified += 1;
            if verified == 8 {
                break;
            }
        }
        diagnostics.push(
            json!({"samples":count,"verified":verified,"fitted_denominator_undefined":undefined}),
        );
        if verified == 8 {
            successful += 1;
        }
        if successful == 2 {
            return Ok(diagnostics);
        }
    }
    Err(format!(
        "could not validate eight nonsingular samples on two unused primes: {}",
        json!(diagnostics)
    ))
}

#[cfg(test)]
mod tests;
